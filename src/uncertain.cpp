// rgraphtool: native C++ uncertain network reconstruction, measured networks
// (homogeneous and heterogeneous errors), extraneous edge probability estimates,
// latent Poisson multigraphs (EM and Bayesian SBM), and conditional edge
// probabilities (Peixoto 2018 PRX, Peixoto 2020 PRE).
//
// Copyright (C) 2006-2026 Tiago de Paula Peixoto (graph-tool algorithms)
// Copyright (C) 2026 Diogo Melo (R port)
//
// This program is free software; you can redistribute it and/or modify it
// under the terms of the GNU Lesser General Public License as published by the
// Free Software Foundation; either version 3 of the License, or (at your
// option) any later version.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>
#include "dyn_sbm.h"
#include "edge_count_prior.h"
#include "graph_types.h"

namespace {

using namespace rgt_dyn;

enum MeasModel {
    MODEL_MEASURED = 0,
    MODEL_MIXED = 1,
    MODEL_UNCERTAIN = 2,
    MODEL_LATENT_MULTI = 3,
    MODEL_LLR = 4,
    MODEL_LATENT_POISSON = 5
};

// Measurement hook of the latent Poisson state: the log-likelihood of a dyad's
// data given its latent multiplicity w, up to a constant that does not depend
// on w. `i` is the dyad's row in the listed dyads, or -1 for an unlisted one.
// (rgraphtool extension; not in graph-tool 3.9.)
class DyadMeasurement {
public:
    virtual ~DyadMeasurement() = default;
    virtual double ll(int i, bool loop, long w) const = 0;
    // ll(w) = -inf for every w above this
    virtual long w_max(int, bool) const { return std::numeric_limits<long>::max(); }
};

// Deterministic erasure: a listed (observed) dyad has w > 0 and an unlisted
// one w = 0. Unobserved self-loops are free when the state allows them.
class ErasedMeasurement : public DyadMeasurement {
public:
    explicit ErasedMeasurement(bool free_loops) : _free_loops(free_loops) {}
    double ll(int i, bool loop, long w) const override {
        if (i >= 0) return w > 0 ? 0.0 : -INF;
        if (loop && _free_loops) return 0.0;
        return w == 0 ? 0.0 : -INF;
    }
    long w_max(int i, bool loop) const override {
        if (i >= 0 || (loop && _free_loops)) return std::numeric_limits<long>::max();
        return 0;
    }
private:
    bool _free_loops;
};

// Edge / no edge: ll(w > 0) = r, ll(0) = 0, r the dyad's log-likelihood ratio.
// r = +inf: the dyad must be an edge.
class BinaryMeasurement : public DyadMeasurement {
public:
    BinaryMeasurement(std::vector<double> r, double def) : _r(std::move(r)), _def(def) {}
    double ll(int i, bool, long w) const override {
        double r = i >= 0 ? _r[i] : _def;
        if (r == INF) return w > 0 ? 0.0 : -INF;
        return w > 0 ? r : 0.0;
    }
    long w_max(int i, bool) const override {
        double r = i >= 0 ? _r[i] : _def;
        return r == -INF ? 0 : std::numeric_limits<long>::max();
    }
private:
    std::vector<double> _r;
    double _def;
};

// ll(0..W) given per dyad (CSR), -inf above W. Unlisted dyads use the default
// table, or carry no data (ll = 0 for every w) when it is empty.
class TableMeasurement : public DyadMeasurement {
public:
    TableMeasurement(std::vector<int> off, std::vector<double> val, std::vector<double> def)
        : _off(std::move(off)), _val(std::move(val)), _def(std::move(def)) {}
    double ll(int i, bool, long w) const override {
        if (i >= 0) {
            long len = _off[i + 1] - _off[i];
            return w < len ? _val[_off[i] + w] : -INF;
        }
        if (_def.empty()) return 0.0;
        return w < static_cast<long>(_def.size()) ? _def[w] : -INF;
    }
    long w_max(int i, bool) const override {
        if (i >= 0) return static_cast<long>(_off[i + 1] - _off[i]) - 1;
        return _def.empty() ? std::numeric_limits<long>::max() : static_cast<long>(_def.size()) - 1;
    }
private:
    std::vector<int> _off;
    std::vector<double> _val, _def;
};

// The count families keep one record per listed dyad. Unlisted dyads use a
// default record (zero counts at default exposures), stored last, or carry no
// data. ll(0) is precomputed by the caller.
class RecordMeasurement : public DyadMeasurement {
public:
    RecordMeasurement(std::vector<double> l0, bool has_def)
        : _l0(std::move(l0)), _has_def(has_def) {}
    double ll(int i, bool, long w) const override {
        int r = i;
        if (i < 0) {
            if (!_has_def) return 0.0;
            r = static_cast<int>(_l0.size()) - 1;
        }
        return w == 0 ? _l0[r] : ll_pos(r, static_cast<double>(w));
    }
protected:
    virtual double ll_pos(int r, double w) const = 0;
    std::vector<double> _l0;
    bool _has_def;
};

// Poisson counts: total count N and total exposure E, ll(w) = N log w - w E.
class PoissonMeasurement : public RecordMeasurement {
public:
    PoissonMeasurement(std::vector<double> N, std::vector<double> E,
                       std::vector<double> l0, bool has_def)
        : RecordMeasurement(std::move(l0), has_def), _N(std::move(N)), _E(std::move(E)) {}
protected:
    double ll_pos(int r, double w) const override {
        return (_N[r] > 0.0 ? _N[r] * std::log(w) : 0.0) - w * _E[r];
    }
private:
    std::vector<double> _N, _E;
};

// Detected / not detected per occasion: the exposures of the detected
// occasions (CSR) and the summed exposure U of the others,
// ll(w) = sum_detected log(1 - exp(-w eps)) - w U.
class DetectionMeasurement : public RecordMeasurement {
public:
    DetectionMeasurement(std::vector<int> off, std::vector<double> eps, std::vector<double> U,
                         std::vector<double> l0, bool has_def)
        : RecordMeasurement(std::move(l0), has_def), _off(std::move(off)),
          _eps(std::move(eps)), _U(std::move(U)) {}
protected:
    double ll_pos(int r, double w) const override {
        double s = -w * _U[r];
        for (int j = _off[r]; j < _off[r + 1]; ++j) s += std::log(-std::expm1(-w * _eps[j]));
        return s;
    }
private:
    std::vector<int> _off;
    std::vector<double> _eps, _U;
};

// Negative binomial counts per occasion (CSR), mean w eps and shape phi:
// ll(w) = c + sum [n log(w eps) - (n + phi) log(phi + w eps)], c the terms
// of the negative binomial that the Poisson likelihood at w = 0 lacks.
class NegBinMeasurement : public RecordMeasurement {
public:
    NegBinMeasurement(std::vector<int> off, std::vector<double> eps, std::vector<double> n,
                      std::vector<double> cpos, double phi, std::vector<double> l0, bool has_def)
        : RecordMeasurement(std::move(l0), has_def), _off(std::move(off)), _eps(std::move(eps)),
          _n(std::move(n)), _cpos(std::move(cpos)), _phi(phi) {}
protected:
    double ll_pos(int r, double w) const override {
        double s = _cpos[r];
        for (int j = _off[r]; j < _off[r + 1]; ++j) {
            double mu = w * _eps[j];
            s += (_n[j] > 0.0 ? _n[j] * std::log(mu) : 0.0) - (_n[j] + _phi) * std::log(_phi + mu);
        }
        return s;
    }
private:
    std::vector<int> _off;
    std::vector<double> _eps, _n, _cpos;
    double _phi;
};

// Prefix sums of integer weights that change one at a time.
class WeightTree {
public:
    void assign(const std::vector<long>& w) {
        _t.assign(w.size() + 1, 0);
        for (size_t i = 0; i < w.size(); ++i) add(i, w[i]);
    }
    void add(size_t i, long d) {
        for (size_t k = i + 1; k < _t.size(); k += k & (~k + 1)) _t[k] += d;
    }
    // sum of the first n weights
    long prefix(size_t n) const {
        long x = 0;
        for (size_t k = n; k > 0; k -= k & (~k + 1)) x += _t[k];
        return x;
    }
    // the position i with prefix(i) <= x < prefix(i + 1)
    size_t find(long x) const {
        size_t pos = 0, step = 1;
        while ((step << 1) < _t.size()) step <<= 1;
        for (; step > 0; step >>= 1) {
            size_t nx = pos + step;
            if (nx < _t.size() && _t[nx] <= x) { pos = nx; x -= _t[nx]; }
        }
        return pos;
    }
private:
    std::vector<long> _t;
};

class UncertainEngine {
public:
    UncertainEngine(int model, int N, bool directed, bool self_loops,
                    bool dc, bool dist, size_t q_max, int levels)
        : _model(model), _N(N), _directed(directed), _self_loops(self_loops),
          _prior(N, directed, dc, dist, q_max, levels) {
        if (directed) _M_dyads = self_loops ? int64_t(N) * N : int64_t(N) * (N - 1);
        else _M_dyads = self_loops ? int64_t(N) * (N + 1) / 2 : int64_t(N) * (N - 1) / 2;
    }

    // Bipartite mode: only cross-type dyads exist (n0 * n1 of them, twice that
    // when directed), so unobserved same-type pairs carry no measurements and
    // can never become latent edges. Call before any setup_*().
    void set_types(const std::vector<int>& t) {
        _typed = true;
        _vtype = t;
        _v_by_type[0].clear();
        _v_by_type[1].clear();
        for (int v = 0; v < _N; ++v) _v_by_type[t[v]].push_back(v);
        int64_t n0 = static_cast<int64_t>(_v_by_type[0].size());
        int64_t n1 = static_cast<int64_t>(_v_by_type[1].size());
        _M_dyads = _directed ? 2 * n0 * n1 : n0 * n1;
        _prior.set_types(t);
    }

    int N() const { return _N; }
    bool directed() const { return _directed; }
    bool self_loops() const { return _self_loops; }
    int model() const { return _model; }

    // Prior for the number of latent edges (total multiplicity), part of the
    // entropy and of every edge move. T is the number of dyads that can hold
    // an edge (the cross-type pairs of a bipartite state).
    void set_edge_count_prior(const RgtEdgeCountPrior& p) { _ec = p; }
    double edge_count_S(long E) const {
        return rgt_edge_count_dl(_ec, static_cast<double>(E), static_cast<double>(_M_dyads));
    }
    // Change of the edge-count prior when m edges are added to the current
    // state: part of the full conditional of a multiplicity, with the dyad's
    // own edges removed first.
    double edge_count_delta(long m) const {
        if (_ec.kind == RGT_EC_NONE || m == 0) return 0.0;
        long E0 = _prior.base().E();
        return edge_count_S(E0 + m) - edge_count_S(E0);
    }
    // The deprecated density = TRUE asks for the Poisson prior for one call.
    double edge_count_S(long E, bool density, double aE) const {
        if (!density) return edge_count_S(E);
        RgtEdgeCountPrior p;
        p.kind = RGT_EC_POISSON;
        p.aE = aE;
        return rgt_edge_count_dl(p, static_cast<double>(E), static_cast<double>(_M_dyads));
    }
    DynBlockPrior& prior() { return _prior; }
    const DynBlockPrior& prior() const { return _prior; }

    uint64_t key(int u, int v) const {
        if (!_directed && u > v) std::swap(u, v);
        return pair_key(u, v);
    }

    bool valid_dyad(int u, int v) const {
        if (u < 0 || u >= _N || v < 0 || v >= _N) return false;
        if (!_self_loops && u == v) return false;
        if (_typed && _vtype[u] == _vtype[v]) return false;
        return true;
    }

    // Uniformly sample a valid dyad (u, v) from all _M_dyads with exact prob 1/_M_dyads
    std::pair<int, int> sample_uniform_dyad(Rng& rng) const {
        if (_typed) {
            int u = _v_by_type[0][rng.index(_v_by_type[0].size())];
            int v = _v_by_type[1][rng.index(_v_by_type[1].size())];
            if (_directed && rng.unif() < 0.5) std::swap(u, v);
            else if (!_directed && u > v) std::swap(u, v);
            return {u, v};
        }
        if (_directed) {
            int u = static_cast<int>(rng.index(static_cast<size_t>(_N)));
            if (_self_loops) {
                int v = static_cast<int>(rng.index(static_cast<size_t>(_N)));
                return {u, v};
            }
            int v = static_cast<int>(rng.index(static_cast<size_t>(_N - 1)));
            if (v >= u) ++v;
            return {u, v};
        } else {
            if (_self_loops) {
                // Exact bijection from [0..N] x [0..N-1] (size N(N+1)=2M) to 0<=u<=v<N
                int a = static_cast<int>(rng.index(static_cast<size_t>(_N + 1)));
                int b = static_cast<int>(rng.index(static_cast<size_t>(_N)));
                if (a <= b) return {a, b};
                return {b, a - 1};
            }
            int u = static_cast<int>(rng.index(static_cast<size_t>(_N)));
            int v = static_cast<int>(rng.index(static_cast<size_t>(_N - 1)));
            if (v >= u) ++v;
            if (u > v) std::swap(u, v);
            return {u, v};
        }
    }

    void setup_measured(const std::vector<std::tuple<int, int, long, long>>& obs,
                        long n_def, long x_def, double alpha, double beta,
                        double mu, double nu, double lp, double lq) {
        _n_def = n_def; _x_def = x_def;
        _alpha = alpha; _beta = beta; _mu = mu; _nu = nu;
        _lp = lp; _lq = lq;
        _obs_nx.clear();
        _obs_keys.clear();
        _N_meas = 0; _X_meas = 0; _lbinom_const = 0.0;
        for (const auto& [u0, v0, ni, xi] : obs) {
            if (!valid_dyad(u0, v0)) continue;
            uint64_t k = key(u0, v0);
            if (_obs_nx.find(k) == _obs_nx.end()) _obs_keys.push_back(k);
            _obs_nx[k] = {ni, xi};
        }
        for (const auto& [k, nx] : _obs_nx) {
            _N_meas += nx.first;
            _X_meas += nx.second;
            _lbinom_const += lbinom_d(static_cast<double>(nx.first), static_cast<double>(nx.second));
        }
        int64_t n_unobs = _M_dyads - static_cast<int64_t>(_obs_nx.size());
        _N_meas += n_unobs * n_def;
        _X_meas += n_unobs * x_def;
        _lbinom_const += static_cast<double>(n_unobs) *
                         lbinom_d(static_cast<double>(n_def), static_cast<double>(x_def));
        if (_model == MODEL_MIXED) sync_mixed_q();
    }

    void sync_mixed_q() {
        // ra: log P(n, x | edge), per-dyad missed-edge rate ~ Beta(alpha, beta)
        // rb: log P(n, x | no edge), per-dyad spurious rate ~ Beta(mu, nu),
        //     or a fixed rate exp(_lq) shared by all dyads
        auto tf = [&](double n, double x) -> std::pair<double, double> {
            double ra = lbeta_d(n - x + _alpha, x + _beta) - lbeta_d(_alpha, _beta);
            double rb = std::isnan(_lq)
                ? lbeta_d(x + _mu, n - x + _nu) - lbeta_d(_mu, _nu)
                : x * _lq + (n - x) * log1mexp_d(_lq);
            return {ra, rb};
        };
        _obs_q.clear();
        double rb_sum = 0.0;
        for (const auto& [k, nx] : _obs_nx) {
            auto [ra, rb] = tf(static_cast<double>(nx.first), static_cast<double>(nx.second));
            _obs_q[k] = ra - rb;
            rb_sum += rb;
        }
        auto [dra, drb] = tf(static_cast<double>(_n_def), static_cast<double>(_x_def));
        _q_def = dra - drb;
        int64_t n_unobs = _M_dyads - static_cast<int64_t>(_obs_nx.size());
        _S_const = static_cast<double>(n_unobs) * drb + rb_sum;
        recompute_q_sum();
    }

    void setup_uncertain(const std::vector<std::tuple<int, int, double>>& obs_prob,
                         double q_default) {
        _obs_q.clear();
        _obs_keys.clear();
        for (const auto& [u0, v0, qv] : obs_prob) {
            if (!valid_dyad(u0, v0)) continue;
            uint64_t k = key(u0, v0);
            if (_obs_q.find(k) == _obs_q.end()) _obs_keys.push_back(k);
            _obs_q[k] = qv;
        }
        double sum_q = 0.0;
        for (const auto& [k, qv] : _obs_q) sum_q += qv;
        int64_t n_unobs = _M_dyads - static_cast<int64_t>(_obs_q.size());
        double p = (sum_q + static_cast<double>(n_unobs) * q_default) / static_cast<double>(_M_dyads);
        double lp_odds = (p > 0.0 && p < 1.0) ? (std::log(p) - std::log1p(-p)) : 0.0;
        double s_c = 0.0;
        for (auto& [k, qv] : _obs_q) {
            if (qv < 1.0) s_c += std::log1p(-qv);
            if (qv <= 0.0) qv = -INF;
            else if (qv >= 1.0) qv = INF;
            else qv = std::log(qv) - std::log1p(-qv) - lp_odds;
        }
        if (q_default > 0.0 && q_default < 1.0) {
            _q_def = std::log(q_default) - std::log1p(-q_default) - lp_odds;
            s_c += static_cast<double>(n_unobs) * std::log1p(-q_default);
        } else if (q_default >= 1.0) {
            _q_def = INF;
        } else {
            _q_def = -INF;
        }
        if (p < 1.0) s_c -= static_cast<double>(_M_dyads) * std::log1p(-p);
        _S_const = s_c;
        recompute_q_sum();
    }

    // Per-dyad log-likelihood ratios log P(data | edge) - log P(data | no edge),
    // supplied by the caller; unlisted dyads take llr_default (-Inf: never an
    // edge). log_lik_const = sum over all dyads of log P(data | no edge), so
    // the measurement entropy is -(log_lik_const + sum of llr over edges).
    void setup_llr(const std::vector<std::tuple<int, int, double>>& obs_llr,
                   double llr_default, double log_lik_const) {
        _obs_q.clear();
        _obs_keys.clear();
        for (const auto& [u0, v0, l] : obs_llr) {
            if (!valid_dyad(u0, v0)) continue;
            uint64_t k = key(u0, v0);
            if (_obs_q.find(k) == _obs_q.end()) _obs_keys.push_back(k);
            _obs_q[k] = l;
        }
        _q_def = llr_default;
        _S_const = log_lik_const;
        recompute_q_sum();
    }

    // Latent Poisson state: listed dyads (row i of the caller's list) and the
    // measurement that scores their data given the latent multiplicity.
    void setup_latent_poisson(const std::vector<std::pair<int, int>>& dyads,
                              std::shared_ptr<DyadMeasurement> meas, double log_lik_const) {
        _meas = std::move(meas);
        _obs_keys.clear();
        _obs_idx.clear();
        for (size_t i = 0; i < dyads.size(); ++i) {
            auto [u0, v0] = dyads[i];
            if (!valid_dyad(u0, v0)) continue;
            uint64_t k = key(u0, v0);
            if (_obs_idx.find(k) == _obs_idx.end()) {
                _obs_idx[k] = static_cast<int>(i);
                _obs_keys.push_back(k);
            }
        }
        _S_const = log_lik_const;
    }

    int meas_index(uint64_t k) const {
        auto it = _obs_idx.find(k);
        return it == _obs_idx.end() ? -1 : it->second;
    }

    double meas_ll(uint64_t k, long w) const {
        auto [u, v] = unpack_key(k);
        return _meas->ll(meas_index(k), u == v, w);
    }

    // Sum over every dyad of ll(w): listed dyads, unlisted latent edges, and
    // the unlisted dyads at w = 0, which all share one value.
    void recompute_ll_sum() {
        _ll_sum = 0.0;
        _n_ninf_ll = 0;
        int64_t n_seen = 0;
        auto add = [&](double l) {
            if (l == -INF) ++_n_ninf_ll;
            else _ll_sum += l;
        };
        for (uint64_t k : _obs_keys) {
            auto [u, v] = unpack_key(k);
            add(meas_ll(k, _prior.base().get_w(u, v)));
            ++n_seen;
        }
        for (const auto& [k, w] : _prior.base().edge_weights()) {
            if (w <= 0 || _obs_idx.find(k) != _obs_idx.end()) continue;
            auto [u, v] = unpack_key(k);
            if (!valid_dyad(u, v)) continue;
            add(meas_ll(k, w));
            ++n_seen;
        }
        _ll_sum += static_cast<double>(_M_dyads - n_seen) * _meas->ll(-1, false, 0);
    }

    void setup_latent_multi(const std::vector<std::pair<int, int>>& obs_edges) {
        _obs_q.clear();
        _obs_keys.clear();
        for (const auto& [u0, v0] : obs_edges) {
            if (!valid_dyad(u0, v0)) continue;
            uint64_t k = key(u0, v0);
            if (_obs_q.find(k) == _obs_q.end()) {
                _obs_q[k] = INF;
                _obs_keys.push_back(k);
            }
        }
        _q_def = -INF;
        _S_const = 0.0;
        _q_sum = 0.0;
    }

    void init_latent(const std::vector<std::tuple<int, int, long>>& latent_edges,
                     const std::vector<std::vector<int>>& bs) {
        _prior.init(latent_edges, bs);
        recompute_meas_stats();
        rebuild_active();
    }

    void rebuild_active() {
        _active.clear();
        _active_pos.clear();
        for (const auto& [k, w] : _prior.base().edge_weights()) {
            if (w > 0) {
                _active_pos[k] = _active.size();
                _active.push_back(k);
            }
        }
    }

    void recompute_meas_stats() {
        if (_model == MODEL_MEASURED) {
            _M_pos = 0; _T_pos = 0;
            for (const auto& [k, w] : _prior.base().edge_weights()) {
                if (w <= 0) continue;
                auto [u, v] = unpack_key(k);
                if (!valid_dyad(u, v)) continue;
                auto it = _obs_nx.find(k);
                if (it != _obs_nx.end()) {
                    _M_pos += it->second.first;
                    _T_pos += it->second.second;
                } else {
                    _M_pos += _n_def;
                    _T_pos += _x_def;
                }
            }
        } else if (_model == MODEL_MIXED || _model == MODEL_UNCERTAIN || _model == MODEL_LLR) {
            recompute_q_sum();
        } else if (_model == MODEL_LATENT_POISSON) {
            recompute_ll_sum();
        }
    }

    void recompute_q_sum() {
        _q_sum = 0.0;
        _n_inf_q = 0;
        _n_ninf_q = 0;
        for (const auto& [k, w] : _prior.base().edge_weights()) {
            if (w <= 0) continue;
            auto [u, v] = unpack_key(k);
            if (!valid_dyad(u, v)) continue;
            double qv = get_q_val(k);
            if (std::isinf(qv)) {
                if (qv > 0) ++_n_inf_q;
                else ++_n_ninf_q;
            } else {
                _q_sum += qv;
            }
        }
    }

    double get_q_val(uint64_t k) const {
        auto it = _obs_q.find(k);
        return it == _obs_q.end() ? _q_def : it->second;
    }

    std::pair<long, long> get_nx_val(uint64_t k) const {
        auto it = _obs_nx.find(k);
        return it == _obs_nx.end() ? std::make_pair(_n_def, _x_def) : it->second;
    }

    double meas_entropy(bool density = false, double aE = 1.0) const {
        double S = 0.0;
        if (_model == MODEL_MEASURED) {
            S = meas_entropy_from(_M_pos, _T_pos);
        } else if (_model == MODEL_MIXED || _model == MODEL_UNCERTAIN || _model == MODEL_LLR) {
            if (_n_ninf_q > 0) return INF;
            S = -(_S_const + _q_sum);
        } else if (_model == MODEL_LATENT_MULTI) {
            S = 0.0;
        } else if (_model == MODEL_LATENT_POISSON) {
            if (_n_ninf_ll > 0) return INF;
            S = -(_S_const + _ll_sum);
        }
        // -ln P(E); for the Poisson, 3.9 had the sign of the E terms reversed
        S += edge_count_S(_prior.base().E(), density, aE);
        return S;
    }

    double total_entropy(bool sbm = true, bool density = false, double aE = 1.0) const {
        double S = meas_entropy(density, aE);
        if (sbm) S += _prior.entropy();
        return S;
    }

    std::pair<double, double> p_posterior() const {
        return {static_cast<double>(_M_pos - _T_pos) + _alpha,
                static_cast<double>(_T_pos) + _beta};
    }
    std::pair<double, double> q_posterior() const {
        return {static_cast<double>(_X_meas - _T_pos) + _mu,
                static_cast<double>(_N_meas - _X_meas - (_M_pos - _T_pos)) + _nu};
    }

    double edge_move_dS(int u, int v, long dm, bool density = false, double aE = 1.0) {
        if (!valid_dyad(u, v)) return INF;
        long w0 = _prior.base().get_w(u, v);
        long w1 = w0 + dm;
        if (w1 < 0) return INF;
        if (dm == 0) return 0.0;

        uint64_t k = key(u, v);
        double dS_meas = 0.0;
        if (_model == MODEL_LATENT_MULTI) {
            bool is_obs = (_obs_q.find(k) != _obs_q.end());
            if (u == v && _self_loops) {
                if (is_obs && w1 == 0) return INF;
            } else {
                if (is_obs && w1 == 0) return INF;
                if (!is_obs && w1 > 0) return INF;
            }
        } else if (_model == MODEL_LATENT_POISSON) {
            // every change of multiplicity is scored, not only zero crossings
            double l0 = meas_ll(k, w0), l1 = meas_ll(k, w1);
            if (l1 == -INF) return INF;
            if (l0 == -INF) return -INF;
            dS_meas = -(l1 - l0);
        } else if (_model == MODEL_MEASURED) {
            if ((w0 == 0 && w1 > 0) || (w0 > 0 && w1 == 0)) {
                auto [ni, xi] = get_nx_val(k);
                int sgn = (w1 > 0) ? 1 : -1;
                dS_meas = meas_entropy_from(_M_pos + sgn * ni, _T_pos + sgn * xi) -
                          meas_entropy_from(_M_pos, _T_pos);
            }
        } else if (_model == MODEL_MIXED || _model == MODEL_UNCERTAIN || _model == MODEL_LLR) {
            if ((w0 == 0 && w1 > 0) || (w0 > 0 && w1 == 0)) {
                double qv = get_q_val(k);
                if (w1 > 0) {
                    if (std::isinf(qv)) return (qv < 0) ? INF : 0.0;
                    dS_meas = -qv;
                } else {
                    if (std::isinf(qv)) return (qv > 0) ? INF : 0.0;
                    dS_meas = +qv;
                }
            }
        }
        if (std::isinf(dS_meas)) return dS_meas;

        double dS_dens = 0.0;
        if (density || _ec.kind != RGT_EC_NONE) {
            long E0 = _prior.base().E(), E1 = E0 + dm;
            dS_dens = edge_count_S(E1, density, aE) - edge_count_S(E0, density, aE);
            if (std::isinf(dS_dens)) return dS_dens;
        }

        double dS_sbm = _prior.edge_delta(u, v, dm, false);
        return dS_meas + dS_dens + dS_sbm;
    }

    double apply_edge_move(int u, int v, long dm, bool density = false, double aE = 1.0) {
        long w0 = _prior.base().get_w(u, v);
        long w1 = w0 + dm;
        uint64_t k = key(u, v);
        double dS_meas = 0.0;
        if (_model == MODEL_LATENT_POISSON) {
            double l0 = meas_ll(k, w0), l1 = meas_ll(k, w1);
            if (l0 == -INF) --_n_ninf_ll; else { _ll_sum -= l0; dS_meas += l0; }
            if (l1 == -INF) ++_n_ninf_ll; else { _ll_sum += l1; dS_meas -= l1; }
        } else if (_model == MODEL_MEASURED) {
            if ((w0 == 0 && w1 > 0) || (w0 > 0 && w1 == 0)) {
                auto [ni, xi] = get_nx_val(k);
                int sgn = (w1 > 0) ? 1 : -1;
                double s_old = meas_entropy_from(_M_pos, _T_pos);
                _M_pos += sgn * ni;
                _T_pos += sgn * xi;
                dS_meas = meas_entropy_from(_M_pos, _T_pos) - s_old;
            }
        } else if (_model == MODEL_MIXED || _model == MODEL_UNCERTAIN || _model == MODEL_LLR) {
            if ((w0 == 0 && w1 > 0) || (w0 > 0 && w1 == 0)) {
                double qv = get_q_val(k);
                int sgn = (w1 > 0) ? 1 : -1;
                if (std::isinf(qv)) {
                    if (qv > 0) _n_inf_q += sgn;
                    else _n_ninf_q += sgn;
                } else {
                    _q_sum += static_cast<double>(sgn) * qv;
                    dS_meas = -static_cast<double>(sgn) * qv;
                }
            }
        }
        double dS_dens = 0.0;
        if (density || _ec.kind != RGT_EC_NONE) {
            long E0 = _prior.base().E(), E1 = E0 + dm;
            dS_dens = edge_count_S(E1, density, aE) - edge_count_S(E0, density, aE);
        }
        double dS_sbm = _prior.edge_delta(u, v, dm, true);
        if (_samp_on) {
            if (_directed) {
                _samp_out.add(_samp_pos[u], dm);
                _samp_in.add(_samp_pos[v], dm);
            } else if (u == v) {
                _samp_out.add(_samp_pos[u], 2 * dm);
            } else {
                _samp_out.add(_samp_pos[u], dm);
                _samp_out.add(_samp_pos[v], dm);
            }
        }
        if (w0 == 0 && w1 > 0) active_insert(k);
        else if (w0 > 0 && w1 == 0) active_erase(k);
        return dS_meas + dS_dens + dS_sbm;
    }

    double get_edge_lprob(int u, int v, double epsilon = 1e-8) {
        if (!valid_dyad(u, v)) return -INF;
        long w0 = _prior.base().get_w(u, v);
        if (w0 > 0) apply_edge_move(u, v, -w0);

        if (_model == MODEL_LATENT_POISSON) {
            // P(w > 0 | rest): terms ll(m) - dS_sbm(0 -> m), with ll(0) for m = 0
            int i = meas_index(key(u, v));
            bool loop = (u == v);
            long wmax = std::min(1024L, _meas->w_max(i, loop));
            double pos = -INF, prev = -INF;
            for (long m = 1; m <= wmax; ++m) {
                double lm = _meas->ll(i, loop, m);
                if (lm == -INF) continue;
                double lt = lm - _prior.edge_delta(u, v, m, false) - edge_count_delta(m);
                double new_pos = log_sum_exp(pos, lt);
                bool conv = (m > 2 && lt < prev && std::exp(lt - new_pos) < epsilon);
                pos = new_pos;
                prev = lt;
                if (conv) break;
            }
            double l0 = _meas->ll(i, loop, 0);
            if (w0 > 0) apply_edge_move(u, v, w0);
            if (pos == -INF) return -INF;
            return pos - log_sum_exp(l0, pos);
        }

        double lse_pos = -INF;
        double lse_all = 0.0;
        double prev_term = 0.0;
        for (long m = 1; m <= 1024; ++m) {
            double dS = edge_move_dS(u, v, m);
            if (std::isinf(dS) && dS > 0) {
                if (m == 1) {
                    if (w0 > 0) apply_edge_move(u, v, w0);
                    return -INF;
                }
                break;
            }
            double lt = -dS;
            double new_pos = log_sum_exp(lse_pos, lt);
            lse_all = log_sum_exp(lse_all, lt);
            bool conv = (m > 2 && lt < prev_term && std::exp(lt - new_pos) < epsilon);
            lse_pos = new_pos;
            prev_term = lt;
            if (conv) break;
        }
        if (w0 > 0) apply_edge_move(u, v, w0);
        return lse_pos - lse_all;
    }

    // Exact conditional distribution of the multiplicity of (u, v) given the
    // rest of the state (latent Poisson model): log P(w = 0..w_max). Terms
    // are summed past w_max until they fall below epsilon, so the returned
    // probabilities are not renormalised over 0..w_max.
    std::vector<double> edge_mult_lprobs(int u, int v, long w_max, double epsilon) {
        std::vector<double> out(static_cast<size_t>(w_max) + 1, -INF);
        if (!valid_dyad(u, v)) return out;
        long w0 = _prior.base().get_w(u, v);
        if (w0 > 0) apply_edge_move(u, v, -w0);
        int i = meas_index(key(u, v));
        bool loop = (u == v);
        long cap = std::min(std::max(w_max, 4096L), _meas->w_max(i, loop));
        double tot = _meas->ll(i, loop, 0), prev = -INF;
        if (w_max >= 0) out[0] = tot;
        for (long m = 1; m <= cap; ++m) {
            double lm = _meas->ll(i, loop, m);
            if (lm == -INF) continue;
            double lt = lm - _prior.edge_delta(u, v, m, false) - edge_count_delta(m);
            if (m <= w_max) out[static_cast<size_t>(m)] = lt;
            tot = log_sum_exp(tot, lt);
            bool conv = (m > w_max && m > 2 && lt < prev && std::exp(lt - tot) < epsilon);
            prev = lt;
            if (conv) break;
        }
        if (w0 > 0) apply_edge_move(u, v, w0);
        if (tot > -INF) for (double& x : out) x -= tot;
        return out;
    }

    // Heat-bath update of one dyad (latent Poisson model): the multiplicity
    // is drawn from its full conditional given the rest of the state, with
    // terms beta * [ll(m) - dS_sbm(0 -> m)] summed over m = 0, 1, ... until a
    // decreasing term adds less than epsilon to the total. At beta = inf the
    // largest term is taken. Returns whether the multiplicity changed.
    bool heat_bath_update(int u, int v, Rng& rng, double beta, double epsilon, double& total_dS) {
        if (!valid_dyad(u, v)) return false;
        int i = meas_index(key(u, v));
        bool loop = (u == v);
        long cap = std::min(1L << 20, _meas->w_max(i, loop));
        long w0 = _prior.base().get_w(u, v);
        if (cap == 0 && w0 == 0) return false;
        double dS0 = (w0 > 0) ? apply_edge_move(u, v, -w0) : 0.0;
        bool greedy = std::isinf(beta);
        _hb_terms.clear();
        double l0 = _meas->ll(i, loop, 0);
        _hb_terms.push_back(greedy || l0 == -INF ? l0 : beta * l0);
        double tot = _hb_terms[0], prev = -INF;
        for (long m = 1; m <= cap; ++m) {
            double lm = _meas->ll(i, loop, m);
            if (lm == -INF) { _hb_terms.push_back(-INF); continue; }
            double lt = lm - _prior.edge_delta(u, v, m, false) - edge_count_delta(m);
            if (lt == -INF || std::isnan(lt)) { _hb_terms.push_back(-INF); continue; }
            if (!greedy) lt *= beta;
            _hb_terms.push_back(lt);
            tot = log_sum_exp(tot, lt);
            bool conv = (m > 2 && lt < prev && std::exp(lt - tot) < epsilon);
            prev = lt;
            if (conv) break;
        }
        long w1 = w0;
        if (tot > -INF) {
            if (greedy) {
                w1 = static_cast<long>(std::max_element(_hb_terms.begin(), _hb_terms.end()) - _hb_terms.begin());
            } else {
                double r = rng.unif(), acc = 0.0;
                w1 = -1;
                long last = 0;
                for (size_t m = 0; m < _hb_terms.size(); ++m) {
                    if (_hb_terms[m] == -INF) continue;
                    last = static_cast<long>(m);
                    acc += std::exp(_hb_terms[m] - tot);
                    if (r < acc) { w1 = last; break; }
                }
                if (w1 < 0) w1 = last;
            }
        }
        double dS1 = (w1 > 0) ? apply_edge_move(u, v, w1) : 0.0;
        if (w1 == w0) return false;
        total_dS += dS0 + dS1;
        return true;
    }

    // -----------------------------------------------------------------------
    // Dyads for edge additions informed by the SBM, after graph-tool's
    // SBMEdgeSampler (uncertain/sample_edge_sbm.hh). A dyad is drawn
    //   1. with probability pe, uniformly among the dyads that hold an edge;
    //   2. otherwise with probability pu, uniformly among all valid dyads;
    //   3. otherwise from the SBM: a pair of groups (r, s) with probability
    //      m_rs / E, then u in r and v in s with probability proportional to
    //      k_u + 1 and k_v + 1 (out- and in-degree when directed, and 1 for
    //      every vertex without degree correction).
    // Without edges every dyad is drawn uniformly. Differences from
    // graph-tool: the uniform draw is over the valid dyads (no self-loops
    // unless the state has them, cross-type pairs only in a bipartite
    // state), an SBM draw of an invalid dyad is no move, and the
    // probability of a dyad in a state without edges is that of the uniform
    // draw (graph-tool multiplies it by 1 - pe, which the sampler does not
    // do).
    //
    // The partition does not change during an edge sweep, so the degree
    // weights of the vertices are kept in prefix-sum trees built at the start
    // of the sweep, ordered by group, and updated by apply_edge_move().
    void set_dyad_proposal(bool on, double pe = 0.25, double pu = 0.25) {
        _sbm_prop = on;
        _samp_pe = pe;
        _samp_pu = pu;
    }
    void sampler_begin() {
        const DynSBM& b = _prior.base();
        if (!_sbm_prop || !b.degree_corrected()) return;
        _samp_pos.assign(static_cast<size_t>(_N), 0);
        _samp_start.assign(static_cast<size_t>(std::max(_N, 1)), 0);
        std::vector<long> wo(static_cast<size_t>(_N)), wi(_directed ? static_cast<size_t>(_N) : 0);
        size_t pos = 0;
        for (int r : b.occupied()) {
            _samp_start[r] = pos;
            for (int v : b.members(r)) {
                _samp_pos[v] = pos;
                wo[pos] = b.kout(v) + 1;
                if (_directed) wi[pos] = b.kin(v) + 1;
                ++pos;
            }
        }
        _samp_order.assign(static_cast<size_t>(_N), 0);
        for (int v = 0; v < _N; ++v) _samp_order[_samp_pos[v]] = v;
        _samp_out.assign(wo);
        if (_directed) _samp_in.assign(wi);
        _samp_on = true;
    }
    void sampler_end() { _samp_on = false; }
    // A vertex of group r, with probability proportional to its degree + 1
    // (in-degree with in = true), or uniformly without degree correction.
    int sample_member(int r, bool in, Rng& rng) const {
        const DynSBM& b = _prior.base();
        if (!_samp_on) {
            const std::vector<int>& mem = b.members(r);
            return mem[rng.index(mem.size())];
        }
        long tot = (in ? b.em(r) : b.ep(r)) + b.size(r);
        const WeightTree& t = in ? _samp_in : _samp_out;
        long x = t.prefix(_samp_start[r]) + static_cast<long>(rng.index(static_cast<size_t>(tot)));
        return _samp_order[t.find(x)];
    }
    // Draws a dyad; false if the SBM gave one that cannot hold an edge.
    // `how` is 0 for an edge, 1 for a uniform dyad and 2 for the SBM.
    bool sample_dyad(Rng& rng, int& u, int& v, int& how) const {
        size_t A = _active.size();
        if (A > 0 && rng.unif() < _samp_pe) {
            std::tie(u, v) = unpack_key(_active[rng.index(A)]);
            how = 0;
            return true;
        }
        if (A == 0 || rng.unif() < _samp_pu) {
            std::tie(u, v) = sample_uniform_dyad(rng);
            how = 1;
            return true;
        }
        how = 2;
        const DynSBM& b = _prior.base();
        long T = _directed ? b.E() : 2 * b.E();
        long x = static_cast<long>(rng.index(static_cast<size_t>(T)));
        int r = -1, s = -1;
        for (int g : b.occupied()) {
            if (x < b.ep(g)) { r = g; break; }
            x -= b.ep(g);
        }
        if (r < 0) return false;
        for (const auto& [g, m] : b.m_out()[r]) {
            if (x < m) { s = g; break; }
            x -= m;
        }
        if (s < 0) return false;
        u = sample_member(r, false, rng);
        v = sample_member(s, _directed, rng);
        if (!valid_dyad(u, v)) return false;
        if (!_directed && u > v) std::swap(u, v);
        return true;
    }
    // Log probability that sample_dyad() gives (u, v) in the state where its
    // multiplicity is changed by dm (dm = 0: the current state).
    double dyad_lprob(int u, int v, long dm) const {
        const DynSBM& b = _prior.base();
        long w0 = b.get_w(u, v), w1 = w0 + dm;
        long A1 = static_cast<long>(_active.size()) + ((w0 == 0 && w1 > 0) ? 1 : 0) -
                  ((w0 > 0 && w1 == 0) ? 1 : 0);
        double lu = -std::log(static_cast<double>(_M_dyads));
        if (A1 == 0) return lu;
        double E1 = static_cast<double>(b.E() + dm);
        int r = b.group(u), s = b.group(v);
        bool dc = b.degree_corrected();
        double nr = static_cast<double>(b.size(r)), ns = static_cast<double>(b.size(s));
        double lsbm = -INF;
        if (_directed) {
            long m = b.get_m(r, s) + dm;
            if (m > 0) {
                lsbm = std::log(static_cast<double>(m)) - std::log(E1);
                if (dc) {
                    lsbm += std::log(static_cast<double>(b.kout(u) + dm + 1)) -
                            std::log(static_cast<double>(b.ep(r) + dm) + nr) +
                            std::log(static_cast<double>(b.kin(v) + dm + 1)) -
                            std::log(static_cast<double>(b.em(s) + dm) + ns);
                } else {
                    lsbm -= std::log(nr) + std::log(ns);
                }
            }
        } else {
            bool loop = (u == v);
            long de = (r == s) ? 2 * dm : dm;   // also the change of the stored m_rs
            long m2 = b.get_m(r, s) + de;
            if (m2 > 0) {
                lsbm = std::log(static_cast<double>(m2)) - std::log(2.0 * E1);
                if (dc) {
                    long dk = loop ? 2 * dm : dm;
                    lsbm += std::log(static_cast<double>(b.kout(u) + dk + 1)) -
                            std::log(static_cast<double>(b.ep(r) + de) + nr) +
                            std::log(static_cast<double>(b.kout(v) + dk + 1)) -
                            std::log(static_cast<double>(b.ep(s) + de) + ns);
                } else {
                    lsbm -= std::log(nr) + std::log(ns);
                }
                if (!loop) lsbm += LOG2;
            }
        }
        double lp = log_sum_exp(lsbm + std::log1p(-_samp_pu), lu + std::log(_samp_pu));
        if (_samp_pe <= 0.0) return lp;
        lp += std::log1p(-_samp_pe);
        if (w1 > 0) lp = log_sum_exp(std::log(_samp_pe) - std::log(static_cast<double>(A1)), lp);
        return lp;
    }
    // Number of failures before a success of probability 1 / (mean + 1), and
    // its log probability (graph-tool's proposal of a new multiplicity).
    static long sample_geometric(double mean, Rng& rng) {
        double u;
        do { u = rng.unif(); } while (u <= 0.0);
        return static_cast<long>(std::floor(std::log(u) / (std::log(mean) - std::log1p(mean))));
    }
    static double geometric_lprob(long x, double mean) {
        return static_cast<double>(x) * std::log(mean) - static_cast<double>(x + 1) * std::log1p(mean);
    }
    // graph-tool's edge move (uncertain/uncertain_mcmc.hh): a dyad from
    // sample_dyad(), and a new multiplicity from a geometric distribution of
    // mean m + 2, where m is the current one. The multiplicity can change by
    // more than one, and so pass a value that the measurement forbids.
    void jump_edge_move(Rng& rng, double beta, double& total_dS, size_t& nmoves) {
        int u = 0, v = 0, how = 0;
        bool ok = sample_dyad(rng, u, v, how);
        ++_prop_attempts[how];
        if (!ok) return;
        long m = _prior.base().get_w(u, v);
        long nm = sample_geometric(static_cast<double>(m + 2), rng);
        long dm = nm - m;
        if (dm == 0) return;
        if (m == 0) ++_add_attempts;
        double dS = edge_move_dS(u, v, dm);
        if (std::isnan(dS) || (std::isinf(dS) && dS > 0)) return;
        bool accept;
        if (std::isinf(beta)) {
            accept = dS < 0.0;
        } else {
            double a = dyad_lprob(u, v, dm) - dyad_lprob(u, v, 0) +
                       geometric_lprob(m, static_cast<double>(nm + 2)) -
                       geometric_lprob(nm, static_cast<double>(m + 2));
            accept = rng.unif() < std::exp(-beta * dS + a);
        }
        if (accept) {
            total_dS += apply_edge_move(u, v, dm);
            ++nmoves;
            ++_prop_accepts[how];
            if (m == 0) ++_add_accepts;
        }
    }
    // Move B with informed additions. One step in five is graph-tool's move
    // (jump_edge_move()). Otherwise, with probability 1/2 a dyad from
    // sample_dyad() gains an edge, and with probability 1/2 a uniformly
    // random dyad that holds an edge loses one. The probability of the dyad
    // is taken in the state with one edge fewer on it: the current one for
    // an addition, and the one after the move for a removal.
    //
    // graph-tool makes only the jump move. Alone it proposes a removal 8
    // times less often than the pair of unit steps, and on sparse planted
    // networks it put 2.5 to 4 times fewer new edges per sweep, so it is
    // kept as a minority of the steps.
    void informed_edge_move(Rng& rng, double beta, double& total_dS, size_t& nmoves) {
        int u = 0, v = 0;
        long dm;
        double log_ratio;
        int how = -1;
        if (rng.unif() < 0.2) {
            jump_edge_move(rng, beta, total_dS, nmoves);
            return;
        }
        if (rng.unif() < 0.5) {
            bool ok = sample_dyad(rng, u, v, how);
            ++_prop_attempts[how];
            if (!ok) return;
            dm = +1;
            long w0 = _prior.base().get_w(u, v);
            if (w0 == 0) ++_add_attempts;
            size_t A_after = _active.size() + (w0 == 0 ? 1 : 0);
            log_ratio = -std::log(static_cast<double>(A_after)) - dyad_lprob(u, v, 0);
        } else {
            if (_active.empty()) return;
            size_t A_before = _active.size();
            std::tie(u, v) = unpack_key(_active[rng.index(A_before)]);
            dm = -1;
            log_ratio = dyad_lprob(u, v, -1) + std::log(static_cast<double>(A_before));
        }
        double dS = edge_move_dS(u, v, dm);
        if (std::isnan(dS) || (std::isinf(dS) && dS > 0)) return;
        bool accept = std::isinf(beta) ? (dS < 0.0)
                                       : (rng.unif() < std::exp(-beta * dS + log_ratio));
        if (!accept) return;
        bool fresh = (dm > 0 && _prior.base().get_w(u, v) == 0);
        total_dS += apply_edge_move(u, v, dm);
        ++nmoves;
        if (how >= 0) ++_prop_accepts[how];
        if (fresh) ++_add_accepts;
    }
    Rcpp::List proposal_counts() const {
        Rcpp::CharacterVector nm = Rcpp::CharacterVector::create("edge", "uniform", "sbm");
        Rcpp::NumericVector at(3), ac(3);
        for (int k = 0; k < 3; ++k) {
            at[k] = static_cast<double>(_prop_attempts[k]);
            ac[k] = static_cast<double>(_prop_accepts[k]);
        }
        at.names() = nm;
        ac.names() = Rcpp::clone(nm);
        // proposals to put an edge on a dyad that holds none (move B, with
        // either choice of dyad)
        Rcpp::NumericVector add = Rcpp::NumericVector::create(
            Rcpp::Named("attempts") = static_cast<double>(_add_attempts),
            Rcpp::Named("accepts") = static_cast<double>(_add_accepts));
        return Rcpp::List::create(Rcpp::Named("attempts") = at, Rcpp::Named("accepts") = ac,
                                  Rcpp::Named("new_edges") = add);
    }

    // Exact detailed-balance edge MCMC sweep:
    // - LATENT_MULTI: visits observed edges (min_w=1) and self-loops (min_w=0 if enabled).
    // - MEASURED/MIXED/UNCERTAIN: mixture of:
    //     Move A (p=0.5): pick fixed observed dyad (u,v) in _obs_keys, symmetric +/-1 reflected at 0.
    //     Move B (p=0.5): reversible add/delete pair:
    //       - with prob 0.5, pick uniform dyad from all M dyads, propose w -> w + 1
    //         (reverse picks uniform active edge from A', propose w' -> w' - 1)
    //       - with prob 0.5, pick uniform active edge from A, propose w -> w - 1
    //         (reverse picks uniform dyad from M, propose w' -> w' + 1)
    //   With set_dyad_proposal(true), the dyad of an addition comes from
    //   the SBM-informed sampler instead (informed_edge_move()).
    // - LATENT_POISSON: the same mixture, with a fraction p_hb of the steps
    //   replaced by a heat-bath update of a listed or a uniform dyad.
    void edge_mcmc_sweep(Rng& rng, double beta, int n_steps,
                         double& total_dS, size_t& nattempts, size_t& nmoves,
                         double p_hb = 0.0, double hb_epsilon = 1e-8) {
        if (_N <= 1 || _M_dyads == 0) return;

        if (_model == MODEL_LATENT_MULTI) {
            int steps = std::max(1, n_steps);
            size_t n_obs = _obs_keys.size();
            size_t n_tot = n_obs + (_self_loops ? static_cast<size_t>(_N) : 0);
            if (n_tot == 0) return;
            for (int st = 0; st < steps; ++st) {
                size_t pick = rng.index(n_tot);
                int u, v;
                long min_w;
                if (pick < n_obs) {
                    auto pr = unpack_key(_obs_keys[pick]);
                    u = pr.first; v = pr.second;
                    min_w = 1L;
                } else {
                    u = v = static_cast<int>(pick - n_obs);
                    min_w = (_obs_q.find(key(u, u)) != _obs_q.end()) ? 1L : 0L;
                }
                ++nattempts;
                long w0 = _prior.base().get_w(u, v);
                long w1;
                double log_ratio;
                if (w0 == min_w) {
                    w1 = min_w + 1;
                    log_ratio = -LOG2;
                } else if (rng.unif() < 0.5) {
                    w1 = w0 - 1;
                    log_ratio = (w1 == min_w) ? LOG2 : 0.0;
                } else {
                    w1 = w0 + 1;
                    log_ratio = 0.0;
                }
                long dm = w1 - w0;
                double dS = edge_move_dS(u, v, dm);
                if (std::isinf(dS) && dS > 0) continue;
                bool accept = std::isinf(beta)
                    ? (dS < 0.0)
                    : (rng.unif() < std::exp(-beta * dS + log_ratio));
                if (accept) {
                    total_dS += apply_edge_move(u, v, dm);
                    ++nmoves;
                }
            }
            return;
        }

        int steps = std::max(1, n_steps);
        double log_M = std::log(static_cast<double>(_M_dyads));
        struct SamplerScope {
            UncertainEngine& e;
            explicit SamplerScope(UncertainEngine& x) : e(x) { e.sampler_begin(); }
            ~SamplerScope() { e.sampler_end(); }
        } sampler_scope(*this);
        for (int st = 0; st < steps; ++st) {
            if (_model == MODEL_LATENT_POISSON && p_hb > 0.0 && rng.unif() < p_hb) {
                // dyad chosen independently of the state, so the Gibbs draw is exact
                std::pair<int, int> uv = (!_obs_keys.empty() && rng.unif() < 0.5)
                    ? unpack_key(_obs_keys[rng.index(_obs_keys.size())])
                    : sample_uniform_dyad(rng);
                ++nattempts;
                if (heat_bath_update(uv.first, uv.second, rng, beta, hb_epsilon, total_dS)) ++nmoves;
                continue;
            }
            if (!_obs_keys.empty() && rng.unif() < 0.5) {
                // Move A: observed dyad (state-independent selection)
                auto [u, v] = unpack_key(_obs_keys[rng.index(_obs_keys.size())]);
                if (!valid_dyad(u, v)) continue;
                ++nattempts;
                long w0 = _prior.base().get_w(u, v);
                long w1;
                double log_ratio;
                if (w0 == 0) {
                    w1 = 1;
                    log_ratio = -LOG2;
                } else if (rng.unif() < 0.5) {
                    w1 = w0 - 1;
                    log_ratio = (w1 == 0) ? LOG2 : 0.0;
                } else {
                    w1 = w0 + 1;
                    log_ratio = 0.0;
                }
                long dm = w1 - w0;
                double dS = edge_move_dS(u, v, dm);
                if (std::isinf(dS) && dS > 0) continue;
                bool accept = std::isinf(beta)
                    ? (dS < 0.0)
                    : (rng.unif() < std::exp(-beta * dS + log_ratio));
                if (accept) {
                    total_dS += apply_edge_move(u, v, dm);
                    ++nmoves;
                }
            } else if (_sbm_prop) {
                ++nattempts;
                informed_edge_move(rng, beta, total_dS, nmoves);
            } else {
                // Move B: exact reversible add (uniform dyad) / delete (uniform active edge)
                ++nattempts;
                if (rng.unif() < 0.5) {
                    // Add move: w0 -> w0 + 1
                    auto [u, v] = sample_uniform_dyad(rng);
                    long w0 = _prior.base().get_w(u, v);
                    if (w0 == 0) ++_add_attempts;
                    size_t A_after = _active.size() + (w0 == 0 ? 1 : 0);
                    double log_ratio = log_M - std::log(static_cast<double>(A_after));
                    double dS = edge_move_dS(u, v, +1);
                    if (std::isinf(dS) && dS > 0) continue;
                    bool accept = std::isinf(beta)
                        ? (dS < 0.0)
                        : (rng.unif() < std::exp(-beta * dS + log_ratio));
                    if (accept) {
                        total_dS += apply_edge_move(u, v, +1);
                        ++nmoves;
                        if (w0 == 0) ++_add_accepts;
                    }
                } else {
                    // Delete move: pick uniform active edge, w0 -> w0 - 1
                    if (_active.empty()) continue;
                    size_t A_before = _active.size();
                    uint64_t k = _active[rng.index(A_before)];
                    auto [u, v] = unpack_key(k);
                    double log_ratio = std::log(static_cast<double>(A_before)) - log_M;
                    double dS = edge_move_dS(u, v, -1);
                    if (std::isinf(dS) && dS > 0) continue;
                    bool accept = std::isinf(beta)
                        ? (dS < 0.0)
                        : (rng.unif() < std::exp(-beta * dS + log_ratio));
                    if (accept) {
                        total_dS += apply_edge_move(u, v, -1);
                        ++nmoves;
                    }
                }
            }
        }
    }

    void h_mcmc_step(Rng& rng, double beta_temp, double hstep,
                     double& total_dS, size_t& nattempts, size_t& nmoves) {
        if (_model != MODEL_MIXED) return;
        ++nattempts;
        double hs[4] = {_alpha, _beta, _mu, _nu};
        // With a fixed spurious rate, mu and nu play no role: move alpha, beta only.
        int j = static_cast<int>(rng.index(std::isnan(_lq) ? 4 : 2));
        double old_h = hs[j];
        double lo_f = std::max(1e-4, old_h - hstep);
        double hi_f = old_h + hstep;
        double pf = 1.0 / (hi_f - lo_f);
        double new_h = lo_f + rng.unif() * (hi_f - lo_f);
        double lo_b = std::max(1e-4, new_h - hstep);
        double hi_b = new_h + hstep;
        double pb = 1.0 / (hi_b - lo_b);

        double Sb = meas_entropy();
        hs[j] = new_h;
        _alpha = hs[0]; _beta = hs[1]; _mu = hs[2]; _nu = hs[3];
        sync_mixed_q();
        double Sa = meas_entropy();
        double dS = Sa - Sb;

        bool accept = false;
        if (std::isinf(beta_temp)) accept = (dS < 0.0);
        else {
            double log_a = -beta_temp * dS + std::log(pb) - std::log(pf);
            accept = (log_a >= 0.0 || rng.unif() < std::exp(log_a));
        }
        if (accept) {
            total_dS += dS;
            ++nmoves;
        } else {
            hs[j] = old_h;
            _alpha = hs[0]; _beta = hs[1]; _mu = hs[2]; _nu = hs[3];
            sync_mixed_q();
        }
    }

    double alpha() const { return _alpha; }
    double beta_hp() const { return _beta; }
    double mu() const { return _mu; }
    double nu() const { return _nu; }

private:
    std::vector<double> _hb_terms;   // scratch of heat_bath_update()
    int _model;
    int _N;
    bool _directed, _self_loops;
    int64_t _M_dyads = 0;
    RgtEdgeCountPrior _ec;
    DynBlockPrior _prior;
    bool _typed = false;
    std::vector<int> _vtype;
    std::vector<int> _v_by_type[2];

    gt_hash_map<uint64_t, std::pair<long, long>> _obs_nx;
    std::vector<uint64_t> _obs_keys;
    long _n_def = 1, _x_def = 0;
    int64_t _N_meas = 0, _X_meas = 0, _M_pos = 0, _T_pos = 0;
    double _lbinom_const = 0.0;
    double _alpha = 1.0, _beta = 1.0, _mu = 1.0, _nu = 1.0;
    double _lp = std::numeric_limits<double>::quiet_NaN();
    double _lq = std::numeric_limits<double>::quiet_NaN();

    std::shared_ptr<DyadMeasurement> _meas;
    gt_hash_map<uint64_t, int> _obs_idx;
    double _ll_sum = 0.0;
    int64_t _n_ninf_ll = 0;

    gt_hash_map<uint64_t, double> _obs_q;
    double _q_def = -INF;
    double _S_const = 0.0;
    double _q_sum = 0.0;
    int64_t _n_inf_q = 0, _n_ninf_q = 0;

    std::vector<uint64_t> _active;
    gt_hash_map<uint64_t, size_t> _active_pos;

    // dyad proposals informed by the SBM
    bool _sbm_prop = false, _samp_on = false;
    double _samp_pe = 0.25, _samp_pu = 0.25;
    std::vector<size_t> _samp_pos, _samp_start;
    std::vector<int> _samp_order;
    WeightTree _samp_out, _samp_in;
    size_t _prop_attempts[3] = {0, 0, 0}, _prop_accepts[3] = {0, 0, 0};
    size_t _add_attempts = 0, _add_accepts = 0;

    void active_insert(uint64_t k) {
        if (_active_pos.find(k) != _active_pos.end()) return;
        _active_pos[k] = _active.size();
        _active.push_back(k);
    }

    void active_erase(uint64_t k) {
        auto it = _active_pos.find(k);
        if (it == _active_pos.end()) return;
        size_t pos = it->second;
        uint64_t last = _active.back();
        _active[pos] = last;
        _active_pos[last] = pos;
        _active.pop_back();
        _active_pos.erase(it);
    }

    double meas_entropy_from(int64_t M_pos, int64_t T_pos) const {
        double log_p_term;
        if (std::isnan(_lp)) {
            log_p_term = lbeta_d(static_cast<double>(M_pos - T_pos) + _alpha,
                                 static_cast<double>(T_pos) + _beta) -
                         lbeta_d(_alpha, _beta);
        } else {
            log_p_term = static_cast<double>(M_pos - T_pos) * _lp +
                         static_cast<double>(T_pos) * log1mexp_d(_lp);
        }
        double log_q_term;
        int64_t fp_pos = _X_meas - T_pos;
        int64_t fp_neg = _N_meas - _X_meas - (M_pos - T_pos);
        if (std::isnan(_lq)) {
            log_q_term = lbeta_d(static_cast<double>(fp_pos) + _mu,
                                 static_cast<double>(fp_neg) + _nu) -
                         lbeta_d(_mu, _nu);
        } else {
            log_q_term = static_cast<double>(fp_pos) * _lq +
                         static_cast<double>(fp_neg) * log1mexp_d(_lq);
        }
        return -(_lbinom_const + log_p_term + log_q_term);
    }
};

UncertainEngine build_uncertain_engine(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::NumericVector> edge_prior_,
    Rcpp::Nullable<Rcpp::List> meas = R_NilValue) {
    Rcpp::NumericVector edge_prior = edge_prior_.isNull() ? Rcpp::NumericVector(0)
                                                          : Rcpp::NumericVector(edge_prior_);
    int L = static_cast<int>(bs_list.size());
    size_t qm = std::isinf(q_max) ? 5000 : static_cast<size_t>(q_max);
    UncertainEngine eng(model, N, directed, self_loops, dc, dist, qm, L);
    if (edge_prior.size() >= 4) {
        // (kind, aE, a, b); set_types() below changes only the number of dyads
        RgtEdgeCountPrior ec;
        ec.kind = static_cast<int>(edge_prior[0]);
        ec.aE = edge_prior[1];
        ec.a = edge_prior[2];
        ec.b = edge_prior[3];
        eng.set_edge_count_prior(ec);
    }
    if (vtype.size() > 0) {
        if (vtype.size() != N) Rcpp::stop("vtype must have one entry per vertex");
        eng.set_types(Rcpp::as<std::vector<int>>(vtype));
    }

    if (model == MODEL_MEASURED || model == MODEL_MIXED) {
        std::vector<std::tuple<int, int, long, long>> obs;
        obs.reserve(obs_edges.nrow());
        for (int i = 0; i < obs_edges.nrow(); ++i) {
            obs.emplace_back(obs_edges(i, 0) - 1, obs_edges(i, 1) - 1,
                             static_cast<long>(obs_v1[i]), static_cast<long>(obs_v2[i]));
        }
        eng.setup_measured(obs, static_cast<long>(def1), static_cast<long>(def2),
                           hparams[0], hparams[1], hparams[2], hparams[3], lp, lq);
    } else if (model == MODEL_LLR) {
        std::vector<std::tuple<int, int, double>> obs;
        obs.reserve(obs_edges.nrow());
        for (int i = 0; i < obs_edges.nrow(); ++i) {
            obs.emplace_back(obs_edges(i, 0) - 1, obs_edges(i, 1) - 1, obs_v1[i]);
        }
        eng.setup_llr(obs, def1, def2);
    } else if (model == MODEL_LATENT_POISSON) {
        if (meas.isNull()) Rcpp::stop("the latent Poisson state needs a measurement");
        Rcpp::List ml(meas);
        int family = Rcpp::as<int>(ml["family"]);
        std::vector<std::pair<int, int>> obs;
        obs.reserve(obs_edges.nrow());
        for (int i = 0; i < obs_edges.nrow(); ++i) {
            obs.emplace_back(obs_edges(i, 0) - 1, obs_edges(i, 1) - 1);
        }
        std::shared_ptr<DyadMeasurement> m;
        if (family == 0) {
            m = std::make_shared<ErasedMeasurement>(self_loops);
        } else if (family == 1) {
            m = std::make_shared<BinaryMeasurement>(Rcpp::as<std::vector<double>>(obs_v1), def1);
        } else if (family == 2) {
            std::vector<int> off = Rcpp::as<std::vector<int>>(ml["offsets"]);
            std::vector<double> val = Rcpp::as<std::vector<double>>(ml["values"]);
            if (static_cast<int>(off.size()) != obs_edges.nrow() + 1 ||
                (off.empty() ? 0 : off.back()) != static_cast<int>(val.size())) {
                Rcpp::stop("malformed measurement table");
            }
            m = std::make_shared<TableMeasurement>(
                std::move(off), std::move(val),
                Rcpp::as<std::vector<double>>(ml["default"]));
        } else if (family >= 3 && family <= 5) {
            auto vec = [&](const char* nm) { return Rcpp::as<std::vector<double>>(ml[nm]); };
            bool has_def = Rcpp::as<bool>(ml["has_default"]);
            std::vector<double> l0 = vec("l0");
            size_t nrec = static_cast<size_t>(obs_edges.nrow()) + (has_def ? 1 : 0);
            if (l0.size() != nrec) Rcpp::stop("malformed measurement records");
            if (family == 3) {
                std::vector<double> Nv = vec("N"), Ev = vec("E");
                if (Nv.size() != nrec || Ev.size() != nrec) Rcpp::stop("malformed measurement records");
                m = std::make_shared<PoissonMeasurement>(std::move(Nv), std::move(Ev), std::move(l0), has_def);
            } else {
                std::vector<int> off = Rcpp::as<std::vector<int>>(ml["offsets"]);
                std::vector<double> eps = vec("eps");
                if (off.size() != nrec + 1 || off.back() != static_cast<int>(eps.size())) {
                    Rcpp::stop("malformed measurement records");
                }
                if (family == 4) {
                    std::vector<double> U = vec("U");
                    if (U.size() != nrec) Rcpp::stop("malformed measurement records");
                    m = std::make_shared<DetectionMeasurement>(std::move(off), std::move(eps),
                                                               std::move(U), std::move(l0), has_def);
                } else {
                    std::vector<double> nv = vec("n"), cpos = vec("cpos");
                    if (nv.size() != eps.size() || cpos.size() != nrec) Rcpp::stop("malformed measurement records");
                    m = std::make_shared<NegBinMeasurement>(std::move(off), std::move(eps), std::move(nv),
                                                            std::move(cpos), Rcpp::as<double>(ml["phi"]),
                                                            std::move(l0), has_def);
                }
            }
        } else {
            Rcpp::stop("unknown measurement family");
        }
        eng.setup_latent_poisson(obs, std::move(m), def2);
    } else if (model == MODEL_UNCERTAIN) {
        std::vector<std::tuple<int, int, double>> obs;
        obs.reserve(obs_edges.nrow());
        for (int i = 0; i < obs_edges.nrow(); ++i) {
            obs.emplace_back(obs_edges(i, 0) - 1, obs_edges(i, 1) - 1, obs_v1[i]);
        }
        eng.setup_uncertain(obs, def1);
    } else {
        std::vector<std::pair<int, int>> obs;
        obs.reserve(obs_edges.nrow());
        for (int i = 0; i < obs_edges.nrow(); ++i) {
            obs.emplace_back(obs_edges(i, 0) - 1, obs_edges(i, 1) - 1);
        }
        eng.setup_latent_multi(obs);
    }

    std::vector<std::tuple<int, int, long>> lat;
    lat.reserve(latent_edges.nrow());
    for (int i = 0; i < latent_edges.nrow(); ++i) {
        lat.emplace_back(latent_edges(i, 0) - 1, latent_edges(i, 1) - 1,
                         static_cast<long>(latent_w[i]));
    }
    std::vector<std::vector<int>> bs;
    bs.reserve(L);
    for (int l = 0; l < L; ++l) {
        Rcpp::IntegerVector x = bs_list[l];
        std::vector<int> v(x.size());
        for (R_xlen_t i = 0; i < x.size(); ++i) v[i] = x[i] - 1;
        bs.push_back(std::move(v));
    }
    eng.init_latent(lat, bs);
    return eng;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List cpp_uncertain_entropy(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist, bool sbm, bool density, double aE, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue) {
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    double mS = eng.meas_entropy(density, aE);
    double sS = sbm ? eng.prior().entropy() : 0.0;
    auto pp = eng.p_posterior();
    auto qp = eng.q_posterior();
    return Rcpp::List::create(
        Rcpp::Named("total") = mS + sS,
        Rcpp::Named("measurement") = mS,
        Rcpp::Named("sbm") = sS,
        Rcpp::Named("p_posterior") = Rcpp::NumericVector::create(pp.first, pp.second),
        Rcpp::Named("q_posterior") = Rcpp::NumericVector::create(qp.first, qp.second));
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_uncertain_edge_probs(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist,
    Rcpp::IntegerMatrix query_edges, double epsilon, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue) {
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    int m = query_edges.nrow();
    Rcpp::NumericVector lprobs(m);
    for (int i = 0; i < m; ++i) {
        lprobs[i] = eng.get_edge_lprob(query_edges(i, 0) - 1, query_edges(i, 1) - 1, epsilon);
    }
    return lprobs;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_uncertain_edge_mult_probs(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist,
    Rcpp::IntegerMatrix query_edges, int w_max, double epsilon, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue) {
    if (model != MODEL_LATENT_POISSON) Rcpp::stop("multiplicity probabilities need a latent Poisson state");
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    int m = query_edges.nrow();
    Rcpp::NumericMatrix out(m, w_max + 1);
    for (int i = 0; i < m; ++i) {
        std::vector<double> lp_w = eng.edge_mult_lprobs(query_edges(i, 0) - 1, query_edges(i, 1) - 1,
                                                        static_cast<long>(w_max), epsilon);
        for (int w = 0; w <= w_max; ++w) out(i, w) = lp_w[static_cast<size_t>(w)];
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_uncertain_edge_dS(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist,
    Rcpp::IntegerMatrix query_edges, Rcpp::IntegerVector dm_vec, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue) {
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    int m = query_edges.nrow();
    Rcpp::NumericVector out(m);
    for (int i = 0; i < m; ++i) {
        out[i] = eng.edge_move_dS(query_edges(i, 0) - 1, query_edges(i, 1) - 1,
                                  static_cast<long>(dm_vec[i]));
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_uncertain_check_moves(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist, int nmoves, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue) {
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    Rng rng;
    Rcpp::NumericVector err(nmoves);
    double S = eng.total_entropy();
    for (int i = 0; i < nmoves; ++i) {
        if (rng.unif() < 0.6) {
            int u = static_cast<int>(rng.index(static_cast<size_t>(N)));
            int v = static_cast<int>(rng.index(static_cast<size_t>(N)));
            if (!self_loops && u == v) v = (v + 1) % N;
            long w0 = eng.prior().base().get_w(u, v);
            long dm = (w0 > 0 && rng.unif() < 0.5) ? -1L : 1L;
            if (model == MODEL_LATENT_MULTI) {
                if (obs_edges.nrow() == 0) continue;
                int ei = static_cast<int>(rng.index(static_cast<size_t>(obs_edges.nrow())));
                u = obs_edges(ei, 0) - 1; v = obs_edges(ei, 1) - 1;
                w0 = eng.prior().base().get_w(u, v);
                dm = (w0 > 1 && rng.unif() < 0.5) ? -1L : 1L;
            }
            double dS = eng.edge_move_dS(u, v, dm);
            if (std::isinf(dS)) continue;
            eng.apply_edge_move(u, v, dm);
            double S_new = eng.total_entropy();
            err[i] = std::abs(dS - (S_new - S));
            S = S_new;
        } else {
            int v = static_cast<int>(rng.index(static_cast<size_t>(N)));
            int s = eng.prior().base().random_occupied(rng);
            int r = eng.prior().base().group(v);
            if (s == r) continue;
            if (eng.prior().base().size(r) == 1 && !eng.prior().same_parent(0, r, s)) continue;
            double dS = eng.prior().vertex_move_dS(v, s);
            if (std::isinf(dS)) continue;
            eng.prior().vertex_move(v, s);
            double S_new = eng.total_entropy();
            err[i] = std::abs(dS - (S_new - S));
            S = S_new;
        }
    }
    return err;
}

// Sums of x within the groups g (1-based, 1..n_groups).
// [[Rcpp::export]]
Rcpp::NumericVector cpp_group_sum(Rcpp::NumericVector x, Rcpp::IntegerVector g, int n_groups) {
    if (x.size() != g.size()) Rcpp::stop("x and g differ in length");
    Rcpp::NumericVector out(n_groups);
    for (R_xlen_t i = 0; i < x.size(); ++i) {
        int k = g[i];
        if (k < 1 || k > n_groups) Rcpp::stop("group out of range");
        out[k - 1] += x[i];
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::List cpp_uncertain_reconstruct(
    int model, int N, bool directed, bool self_loops,
    Rcpp::IntegerMatrix obs_edges, Rcpp::NumericVector obs_v1, Rcpp::NumericVector obs_v2,
    double def1, double def2, Rcpp::NumericVector hparams, double lp, double lq,
    Rcpp::IntegerMatrix latent_edges, Rcpp::IntegerVector latent_w,
    Rcpp::List bs_list, bool dc, bool dist,
    int nsamples, int burnin, int thin, double beta,
    double pedges, double ph, double hstep, double c_prop, double d_prop,
    bool collect_partitions, double q_max,
    Rcpp::IntegerVector vtype, Rcpp::Nullable<Rcpp::List> meas = R_NilValue,
    double heat_bath = 0.0, double hb_epsilon = 1e-8,
    Rcpp::Nullable<Rcpp::NumericVector> edge_prior = R_NilValue,
    int merge_split = 3, bool sbm_proposals = false, int gibbs_sweeps = 10) {
    UncertainEngine eng = build_uncertain_engine(
        model, N, directed, self_loops, obs_edges, obs_v1, obs_v2, def1, def2,
        hparams, lp, lq, latent_edges, latent_w, bs_list, dc, dist, q_max, vtype, edge_prior, meas);
    eng.set_dyad_proposal(sbm_proposals);
    Rng rng;
    double total_dS = 0.0;
    size_t nattempts = 0, nmoves = 0;

    int edge_steps = std::max(N * 2, static_cast<int>(obs_edges.nrow()) * 2);
    auto do_sweep = [&]() {
        if (model == MODEL_MIXED && rng.unif() < ph) {
            eng.h_mcmc_step(rng, beta, hstep, total_dS, nattempts, nmoves);
        } else if (rng.unif() < pedges) {
            eng.edge_mcmc_sweep(rng, beta, edge_steps, total_dS, nattempts, nmoves, heat_bath, hb_epsilon);
        } else {
            eng.prior().mcmc_sweep(rng, beta, c_prop, d_prop, total_dS, nattempts, nmoves);
            // merges and splits change the number of groups, which d = 0 fixes
            if (merge_split > 0 && d_prop > 0.0) {
                eng.prior().merge_split_mcmc(rng, beta, c_prop, merge_split, gibbs_sweeps,
                                             total_dS, nattempts, nmoves);
            }
        }
    };

    for (int it = 0; it < burnin; ++it) {
        do_sweep();
        if ((it & 15) == 0) Rcpp::checkUserInterrupt();
    }

    gt_hash_map<uint64_t, long> edge_present_cnt;
    gt_hash_map<uint64_t, long> edge_weight_sum;
    gt_hash_map<uint64_t, double> edge_weight_sq;
    std::vector<double> entropies;
    std::vector<double> p_means, q_means;
    std::vector<double> h_samples;   // MIXED: (alpha, beta, mu, nu) per sample
    std::vector<Rcpp::List> part_samples;
    entropies.reserve(nsamples);
    if (model == MODEL_MEASURED) { p_means.reserve(nsamples); q_means.reserve(nsamples); }
    if (collect_partitions) part_samples.reserve(nsamples);

    int thin_n = std::max(1, thin);
    for (int s = 0; s < nsamples; ++s) {
        for (int t = 0; t < thin_n; ++t) do_sweep();
        for (const auto& [k, w] : eng.prior().base().edge_weights()) {
            if (w > 0) {
                edge_present_cnt[k] += 1;
                edge_weight_sum[k] += w;
                edge_weight_sq[k] += static_cast<double>(w) * static_cast<double>(w);
            }
        }
        entropies.push_back(eng.total_entropy());
        if (model == MODEL_MEASURED) {
            auto pp = eng.p_posterior();
            auto qp = eng.q_posterior();
            p_means.push_back(pp.first / (pp.first + pp.second));
            q_means.push_back(qp.first / (qp.first + qp.second));
        }
        if (model == MODEL_MIXED) {
            h_samples.push_back(eng.alpha());
            h_samples.push_back(eng.beta_hp());
            h_samples.push_back(eng.mu());
            h_samples.push_back(eng.nu());
        }
        if (collect_partitions) part_samples.push_back(eng.prior().export_bs());
        if ((s & 15) == 0) Rcpp::checkUserInterrupt();
    }

    size_t nm = edge_present_cnt.size();
    Rcpp::IntegerVector m_u(nm), m_v(nm);
    Rcpp::NumericVector m_prob(nm), m_mw(nm), m_mw2(nm);
    size_t idx = 0;
    for (const auto& [k, cnt] : edge_present_cnt) {
        auto [u, v] = unpack_key(k);
        m_u[idx] = u + 1;
        m_v[idx] = v + 1;
        m_prob[idx] = static_cast<double>(cnt) / static_cast<double>(nsamples);
        m_mw[idx] = static_cast<double>(edge_weight_sum[k]) / static_cast<double>(nsamples);
        m_mw2[idx] = edge_weight_sq[k] / static_cast<double>(nsamples);
        ++idx;
    }

    const auto& fw = eng.prior().base().edge_weights();
    Rcpp::IntegerMatrix fin_edges(fw.size(), 2);
    Rcpp::IntegerVector fin_w(fw.size());
    size_t fi = 0;
    for (const auto& [k, w] : fw) {
        auto [u, v] = unpack_key(k);
        fin_edges(fi, 0) = u + 1;
        fin_edges(fi, 1) = v + 1;
        fin_w[fi] = static_cast<int>(w);
        ++fi;
    }

    auto pp = eng.p_posterior();
    auto qp = eng.q_posterior();
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("from") = m_u,
        Rcpp::Named("to") = m_v,
        Rcpp::Named("prob") = m_prob,
        Rcpp::Named("mean_weight") = m_mw,
        Rcpp::Named("final_edges") = fin_edges,
        Rcpp::Named("final_weights") = fin_w,
        Rcpp::Named("final_bs") = eng.prior().export_bs(),
        Rcpp::Named("final_hparams") = Rcpp::NumericVector::create(
            eng.alpha(), eng.beta_hp(), eng.mu(), eng.nu()),
        Rcpp::Named("p_posterior") = Rcpp::NumericVector::create(pp.first, pp.second),
        Rcpp::Named("q_posterior") = Rcpp::NumericVector::create(qp.first, qp.second),
        Rcpp::Named("p_samples") = p_means,
        Rcpp::Named("q_samples") = q_means,
        Rcpp::Named("h_samples") = h_samples,
        Rcpp::Named("entropies") = entropies,
        Rcpp::Named("entropy") = eng.total_entropy(),
        Rcpp::Named("dS") = total_dS,
        Rcpp::Named("nattempts") = static_cast<double>(nattempts),
        Rcpp::Named("nmoves") = static_cast<double>(nmoves));
    out["mean_weight_sq"] = m_mw2;
    out["merge_split"] = eng.prior().ms_counts();
    out["edge_proposals"] = eng.proposal_counts();
    if (collect_partitions) {
        Rcpp::List pl(part_samples.size());
        for (size_t i = 0; i < part_samples.size(); ++i) pl[i] = part_samples[i];
        out["partitions"] = pl;
    }
    return out;
}

// Fast O(V + E) Expectation-Maximization algorithm for latent Poisson multigraph
// inference from an erased simple graph (Peixoto 2020 PRE).
// [[Rcpp::export]]
Rcpp::List cpp_latent_multigraph_em(SEXP pointer, double epsilon, int max_niter,
                                    Rcpp::IntegerVector vtype) {
    Graph& graph = get_graph(pointer);
    const Adjacency& g = graph.adjacency;
    int N = static_cast<int>(boost::num_vertices(g));
    bool directed = graph.directed;

    gt_hash_map<uint64_t, int> seen;
    std::vector<std::pair<int, int>> edges;
    std::vector<double> k_out(N, 0.0), k_in(N, 0.0);
    auto er = boost::edges(g);
    for (auto it = er.first; it != er.second; ++it) {
        int u = static_cast<int>(boost::source(*it, g));
        int v = static_cast<int>(boost::target(*it, g));
        if (u == v) continue;
        if (!directed && u > v) std::swap(u, v);
        uint64_t k = pair_key(u, v);
        if (seen.emplace(k, 1).second) {
            edges.emplace_back(u, v);
            k_out[u] += 1.0;
            k_in[v] += 1.0;
            if (!directed) { k_out[v] += 1.0; k_in[u] += 1.0; }
        }
    }

    // Bipartite: only cross-type dyads exist, so there is no self-loop term,
    // and theta is normalised within each type (the out- and in-sums of a type
    // are the edge totals leaving and entering it).
    bool typed = vtype.size() > 0;
    if (typed && vtype.size() != N) Rcpp::stop("vtype must have one entry per vertex");
    auto type_scale = [&](const std::vector<double>& d, double inv[2]) {
        double tot[2] = {0.0, 0.0};
        for (int u = 0; u < N; ++u) tot[vtype[u]] += d[u];
        for (int t = 0; t < 2; ++t) inv[t] = tot[t] > 0.0 ? 1.0 / std::sqrt(tot[t]) : 0.0;
    };

    double sum_ko = 0.0, sum_ki = 0.0;
    for (int i = 0; i < N; ++i) { sum_ko += k_out[i]; sum_ki += k_in[i]; }
    std::vector<double> th_o(N, 0.0), th_i(N, 0.0);
    if (typed && sum_ko > 0.0) {
        double io[2], ii[2];
        type_scale(k_out, io);
        type_scale(directed ? k_in : k_out, ii);
        for (int i = 0; i < N; ++i) {
            th_o[i] = k_out[i] * io[vtype[i]];
            th_i[i] = directed ? k_in[i] * ii[vtype[i]] : th_o[i];
        }
    } else if (sum_ko > 0.0) {
        double inv_so = 1.0 / std::sqrt(sum_ko);
        double inv_si = (directed && sum_ki > 0.0) ? (1.0 / std::sqrt(sum_ki)) : inv_so;
        for (int i = 0; i < N; ++i) {
            th_o[i] = k_out[i] * inv_so;
            th_i[i] = directed ? (k_in[i] * inv_si) : th_o[i];
        }
    }

    int iter = 0;
    int limit = (max_niter > 0) ? max_niter : 100000;
    std::vector<double> d_o(N, 0.0), d_i(N, 0.0);
    double max_diff = 0.0;

    if (sum_ko > 0.0) {
        for (iter = 1; iter <= limit; ++iter) {
            std::fill(d_o.begin(), d_o.end(), 0.0);
            if (directed) std::fill(d_i.begin(), d_i.end(), 0.0);

            for (const auto& [u, v] : edges) {
                double lam = th_o[u] * th_i[v];
                double w = (lam > 1e-12) ? (lam / (-std::expm1(-lam))) : 1.0;
                d_o[u] += w;
                if (directed) d_i[v] += w;
                else d_o[v] += w;
            }
            if (typed) {
                double io[2], ii[2];
                type_scale(d_o, io);
                type_scale(directed ? d_i : d_o, ii);
                max_diff = 0.0;
                for (int u = 0; u < N; ++u) {
                    double no = d_o[u] * io[vtype[u]];
                    double ni = directed ? d_i[u] * ii[vtype[u]] : no;
                    max_diff = std::max(max_diff, std::abs(no - th_o[u]));
                    if (directed) max_diff = std::max(max_diff, std::abs(ni - th_i[u]));
                    th_o[u] = no;
                    th_i[u] = ni;
                }
                if (max_diff < epsilon) break;
                if ((iter & 255) == 0) Rcpp::checkUserInterrupt();
                continue;
            }
            for (int u = 0; u < N; ++u) {
                double lam = th_o[u] * th_i[u];
                d_o[u] += lam;
                if (directed) d_i[u] += lam;
            }
            double tot_o = 0.0, tot_i = 0.0;
            for (int u = 0; u < N; ++u) {
                tot_o += d_o[u];
                if (directed) tot_i += d_i[u];
            }
            double inv_o = (tot_o > 0.0) ? (1.0 / std::sqrt(tot_o)) : 0.0;
            double inv_i = directed ? ((tot_i > 0.0) ? (1.0 / std::sqrt(tot_i)) : 0.0) : inv_o;
            max_diff = 0.0;
            for (int u = 0; u < N; ++u) {
                double no = d_o[u] * inv_o;
                double ni = directed ? (d_i[u] * inv_i) : no;
                max_diff = std::max(max_diff, std::abs(no - th_o[u]));
                if (directed) max_diff = std::max(max_diff, std::abs(ni - th_i[u]));
                th_o[u] = no;
                th_i[u] = ni;
            }
            if (max_diff < epsilon) break;
            if ((iter & 255) == 0) Rcpp::checkUserInterrupt();
        }
    }

    size_t total_out = edges.size() + (typed ? 0 : static_cast<size_t>(N));
    Rcpp::IntegerMatrix out_edges(total_out, 2);
    Rcpp::NumericVector out_w(total_out);
    size_t pos = 0;
    for (const auto& [u, v] : edges) {
        double lam = th_o[u] * th_i[v];
        out_edges(pos, 0) = u + 1;
        out_edges(pos, 1) = v + 1;
        out_w[pos] = (lam > 1e-12) ? (lam / (-std::expm1(-lam))) : 1.0;
        ++pos;
    }
    for (int u = 0; u < N && !typed; ++u) {
        out_edges(pos, 0) = u + 1;
        out_edges(pos, 1) = u + 1;
        out_w[pos] = th_o[u] * th_i[u] * (directed ? 1.0 : 0.5);
        ++pos;
    }

    return Rcpp::List::create(
        Rcpp::Named("edges") = out_edges,
        Rcpp::Named("weights") = out_w,
        Rcpp::Named("theta_out") = th_o,
        Rcpp::Named("theta_in") = th_i,
        Rcpp::Named("niter") = iter,
        Rcpp::Named("delta") = max_diff);
}
