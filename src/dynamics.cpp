// rgraphtool: native C++ network reconstruction from dynamics and behavior
// (Peixoto 2019 PRL, Peixoto 2024, Peixoto 2025 PRX), plus forward simulators
// for Ising, epidemics (SI/SIS/SIR/SIRS), Gaussian, and Potts dynamics.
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
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <memory>
#include <vector>
#include "dyn_sbm.h"
#include "edge_count_prior.h"
#include "graph_types.h"
#include "parallel.h"

namespace {

using namespace rgt_dyn;

constexpr double HALF_LOG_2PI = 0.9189385332046727417803297364056176398614;

enum DynModel {
    DYN_PSEUDO_ISING = 0,
    DYN_ISING_GLAUBER = 1,
    DYN_PSEUDO_CISING = 2,
    DYN_CISING_GLAUBER = 3,
    DYN_EPIDEMICS = 4,
    DYN_PSEUDO_NORMAL = 5,
    DYN_NORMAL_GLAUBER = 6,
    DYN_LINEAR_NORMAL = 7,
    DYN_PSEUDO_POTTS = 8,
    DYN_POTTS_GLAUBER = 9
};

inline bool is_time_series_model(int m) {
    return m == DYN_ISING_GLAUBER || m == DYN_CISING_GLAUBER ||
           m == DYN_EPIDEMICS || m == DYN_NORMAL_GLAUBER ||
           m == DYN_LINEAR_NORMAL || m == DYN_POTTS_GLAUBER;
}

inline double log_2cosh(double x) {
    double ax = std::abs(x);
    return ax + std::log1p(std::exp(-2.0 * ax));
}

inline double log_1p2cosh(double x) {
    double ax = std::abs(x);
    return ax + std::log1p(std::exp(-ax) + std::exp(-2.0 * ax));
}

inline double log_2sinh_over_x(double x) {
    double ax = std::abs(x);
    if (ax < 1e-5) {
        double x2 = ax * ax;
        return LOG2 + x2 / 6.0 - (x2 * x2) / 180.0;
    }
    return ax + std::log(-std::expm1(-2.0 * ax)) - std::log(ax);
}

inline double log_sinh_half(double z) {
    // log(sinh(z / 2)) for z > 0
    double hz = 0.5 * z;
    if (hz < 1e-5) return std::log(hz) + (hz * hz) / 6.0;
    if (hz > 20.0) return hz - LOG2;
    return std::log(std::sinh(hz));
}

inline double log_1mexp_neg_half(double z) {
    // log(1 - exp(-z / 2)) for z > 0
    double hz = 0.5 * z;
    if (hz < 1e-5) return std::log(hz) - 0.5 * hz + (hz * hz) / 24.0;
    return std::log(-std::expm1(-hz));
}

// Discretized Laplace NLL for a single value v with rate lam > 0 and bin width delta > 0
inline double laplace_bin_nll(double v, double lam, double delta) {
    if (lam <= 0.0) return 0.0;
    if (v == 0.0) return -log_1mexp_neg_half(lam * delta);
    return lam * std::abs(v) - log_sinh_half(lam * delta);
}

inline double quantized_nll_from_stats(int64_t E, int64_t K, int64_t k_min, int64_t k_max,
                                       double sum_lgam_m, double delta, double lam,
                                       bool uniform, bool exclude_zero) {
    if (E <= 0) return 0.0;
    double S = 0.0;
    if (uniform) {
        S += static_cast<double>(E) * std::log(static_cast<double>(K));
    } else {
        S += std::log(static_cast<double>(E)) +
             lbinom_d(static_cast<double>(E - 1), static_cast<double>(K - 1)) +
             lgam(static_cast<double>(E + 1)) - sum_lgam_m;
    }

    int64_t span = k_max - k_min;
    bool has_zero_between = exclude_zero && (k_min < 0 && k_max > 0);
    if (K > 2) {
        int64_t avail = span - 1 - (has_zero_between ? 1 : 0);
        if (avail < K - 2) avail = K - 2;
        S += lbinom_d(static_cast<double>(avail), static_cast<double>(K - 2));
    }

    double z1 = static_cast<double>(k_min) * delta;
    double zK = static_cast<double>(k_max) * delta;
    if (lam > 0.0) {
        double z_shift = exclude_zero ? delta : 0.0;
        S += 128.0 + lam * (std::abs(z1) + std::abs(zK) - z_shift) -
             2.0 * log_sinh_half(lam * delta);
        if (K >= 2) S -= LOG2;
    }
    return S;
}

// Quantized MDL distribution prior matching Peixoto (2025 PRX) & graph-tool 3.9
// (including the 128-nat floating-point range encoding constant when E > 0)
[[maybe_unused]] double quantized_dist_nll(const std::vector<double>& vals, double delta, double lam,
                          bool uniform, bool exclude_zero) {
    size_t E = vals.size();
    if (E == 0) return 0.0;
    gt_hash_map<int64_t, int64_t> cnt;
    int64_t k_min = std::numeric_limits<int64_t>::max();
    int64_t k_max = std::numeric_limits<int64_t>::min();
    for (double v : vals) {
        int64_t q = static_cast<int64_t>(std::llround(v / delta));
        cnt[q]++;
        if (q < k_min) k_min = q;
        if (q > k_max) k_max = q;
    }
    double sum_lgam_m = 0.0;
    for (const auto& [q, m] : cnt) {
        sum_lgam_m += lgam(static_cast<double>(m + 1));
    }
    return quantized_nll_from_stats(
        static_cast<int64_t>(E), static_cast<int64_t>(cnt.size()),
        k_min, k_max, sum_lgam_m, delta, lam, uniform, exclude_zero);
}

// O(log K) incremental quantized value histogram for fast edge / theta moves
struct QuantHist {
    bool ready = false;
    double delta = 0.0;
    int64_t E = 0;
    double sum_lgam_m = 0.0;
    std::map<int64_t, int64_t> cnt;

    void clear() {
        ready = false;
        delta = 0.0;
        E = 0;
        sum_lgam_m = 0.0;
        cnt.clear();
    }

    static inline int64_t quantize(double v, double d) {
        return static_cast<int64_t>(std::llround(v / d));
    }

    void rebuild_from_map(double d, const gt_hash_map<uint64_t, double>& edges) {
        cnt.clear();
        E = 0;
        for (const auto& [k, w] : edges) {
            cnt[quantize(w, d)]++;
            ++E;
        }
        refresh_sum();
        delta = d;
        ready = true;
    }

    void rebuild_from_theta(double d, const std::vector<std::vector<double>>& theta, int l) {
        cnt.clear();
        E = static_cast<int64_t>(theta.size());
        for (int i = 0; i < E; ++i) {
            cnt[quantize(theta[i][l], d)]++;
        }
        refresh_sum();
        delta = d;
        ready = true;
    }

    void refresh_sum() {
        double s = 0.0;
        for (const auto& [q, m] : cnt) {
            s += lgam(static_cast<double>(m + 1));
        }
        sum_lgam_m = s;
    }

    double nll(double lam, bool uniform, bool exclude_zero) const {
        if (E <= 0) return 0.0;
        return quantized_nll_from_stats(
            E, static_cast<int64_t>(cnt.size()),
            cnt.begin()->first, cnt.rbegin()->first,
            sum_lgam_m, delta, lam, uniform, exclude_zero);
    }

    double delta_nll(bool has_old, double v_old, bool has_new, double v_new,
                     double lam, bool uniform, bool exclude_zero, double old_nll) const {
        int64_t q_old = has_old ? quantize(v_old, delta) : 0;
        int64_t q_new = has_new ? quantize(v_new, delta) : 0;
        if (has_old == has_new && (!has_old || q_old == q_new)) return 0.0;

        int64_t m_old = 0;
        if (has_old) {
            auto it = cnt.find(q_old);
            if (it != cnt.end()) m_old = it->second;
        }
        int64_t m_new = 0;
        if (has_new) {
            auto it = cnt.find(q_new);
            if (it != cnt.end()) m_new = it->second;
        }

        int64_t E1 = E + (has_new ? 1 : 0) - (has_old ? 1 : 0);
        if (E1 <= 0) return -old_nll;

        int64_t K1 = static_cast<int64_t>(cnt.size()) -
                     ((has_old && m_old == 1) ? 1 : 0) +
                     ((has_new && m_new == 0) ? 1 : 0);

        double sum1 = sum_lgam_m;
        if (has_old) {
            sum1 += lgam(static_cast<double>(m_old)) - lgam(static_cast<double>(m_old + 1));
        }
        if (has_new) {
            sum1 += lgam(static_cast<double>(m_new + 2)) - lgam(static_cast<double>(m_new + 1));
        }

        int64_t k_min1, k_max1;
        if (E == 0) {
            k_min1 = q_new;
            k_max1 = q_new;
        } else {
            bool drop_old = has_old && (m_old == 1);
            if (drop_old && q_old == cnt.begin()->first) {
                k_min1 = (cnt.size() >= 2) ? std::next(cnt.begin())->first : q_new;
            } else {
                k_min1 = cnt.begin()->first;
            }
            if (has_new && q_new < k_min1) k_min1 = q_new;

            if (drop_old && q_old == cnt.rbegin()->first) {
                k_max1 = (cnt.size() >= 2) ? std::next(cnt.rbegin())->first : q_new;
            } else {
                k_max1 = cnt.rbegin()->first;
            }
            if (has_new && q_new > k_max1) k_max1 = q_new;
        }

        return quantized_nll_from_stats(
            E1, K1, k_min1, k_max1, sum1, delta, lam, uniform, exclude_zero) - old_nll;
    }

    void apply(bool has_old, double v_old, bool has_new, double v_new) {
        if (!ready) return;
        int64_t q_old = has_old ? quantize(v_old, delta) : 0;
        int64_t q_new = has_new ? quantize(v_new, delta) : 0;
        if (has_old == has_new && (!has_old || q_old == q_new)) return;

        if (has_old) {
            auto it = cnt.find(q_old);
            if (it != cnt.end()) {
                int64_t m = it->second;
                sum_lgam_m += lgam(static_cast<double>(m)) - lgam(static_cast<double>(m + 1));
                --E;
                if (m == 1) cnt.erase(it);
                else it->second = m - 1;
            }
        }
        if (has_new) {
            auto [it, ins] = cnt.emplace(q_new, 0);
            int64_t m = it->second;
            sum_lgam_m += lgam(static_cast<double>(m + 2)) - lgam(static_cast<double>(m + 1));
            it->second = m + 1;
            ++E;
        }
    }
};

// ---------------------------------------------------------------------------
// graph-tool's bisection sampler (inference/support/bisection_sampler.hh,
// segment_sampler.hh), which proposes a new value of one weight or node
// parameter from an approximation of its conditional distribution.
//
// The function f is the part of the description length that depends on that
// one value: it is minimized by Brent's method over a range that is extended
// while f at its ends is close to the minimum, and every point evaluated on
// the way becomes a node of a piecewise-linear density proportional to
// exp(-beta f). A draw from that density is rounded to its grid cell, so the
// proposal is a distribution over the grid cells, and the probability of a
// cell is the integral of the density over it.

struct BisectArgs {
    double min_bound = -INF;
    double max_bound = INF;
    double tol = 2e-3;       // tolerance of Brent's method
    double ftol = 100.0;     // extend a side while f there is this close to the minimum
    size_t nmax_extend = 8;  // at most this many extensions
};

// Piecewise-linear density through the points (x_i, exp(w_i)), x sorted
// (graph-tool's SegmentSampler). One point is a point mass.
class SegSampler {
public:
    void build(const std::map<double, double>& fc, double beta) {
        _xs.clear();
        _p.clear();
        _cum.clear();
        double fmin = INF;
        for (const auto& [x, fx] : fc) fmin = std::min(fmin, fx);
        for (const auto& [x, fx] : fc) {
            _xs.push_back(x);
            _p.push_back(std::exp(-beta * (fx - fmin)));
        }
        _cum.assign(_xs.size(), 0.0);
        for (size_t i = 0; i + 1 < _xs.size(); ++i) {
            _cum[i + 1] = _cum[i] + 0.5 * (_p[i] + _p[i + 1]) * (_xs[i + 1] - _xs[i]);
        }
        _Z = _xs.empty() ? 0.0 : _cum.back();
    }

    bool empty() const { return _xs.empty(); }
    double lo() const { return _xs.front(); }
    double hi() const { return _xs.back(); }

    double sample(Rng& rng) const {
        if (_xs.size() == 1 || !(_Z > 0.0)) return _xs[0];
        double r = rng.unif() * _Z;
        size_t i = static_cast<size_t>(
            std::upper_bound(_cum.begin(), _cum.end(), r) - _cum.begin());
        i = (i == 0) ? 0 : i - 1;
        if (i + 1 >= _xs.size()) i = _xs.size() - 2;
        double dx = _xs[i + 1] - _xs[i];
        double y = 2.0 * (r - _cum[i]) / dx;  // (2 p_i + d t) t = y, d = p_{i+1} - p_i
        double d = _p[i + 1] - _p[i];
        double den = _p[i] + std::sqrt(std::max(0.0, _p[i] * _p[i] + d * y));
        double t = (den > 0.0) ? y / den : 0.0;
        if (!(t >= 0.0)) t = 0.0;
        if (t > 1.0) t = 1.0;
        return _xs[i] + t * dx;
    }

    // probability of the interval [a, b), which may reach beyond the support
    double mass(double a, double b) const {
        if (_xs.empty()) return 0.0;
        if (_xs.size() == 1 || !(_Z > 0.0)) return (a <= _xs[0] && _xs[0] < b) ? 1.0 : 0.0;
        a = std::max(a, _xs.front());
        b = std::min(b, _xs.back());
        if (!(b > a)) return 0.0;
        size_t i = static_cast<size_t>(
            std::upper_bound(_xs.begin(), _xs.end(), a) - _xs.begin());
        i = (i == 0) ? 0 : i - 1;
        double m = 0.0;
        for (; i + 1 < _xs.size() && _xs[i] < b; ++i) {
            double ai = std::max(a, _xs[i]);
            double bi = std::min(b, _xs[i + 1]);
            if (!(bi > ai)) continue;
            // the density is linear on the segment: its integral is the
            // width times the density at the middle
            double t = (0.5 * (ai + bi) - _xs[i]) / (_xs[i + 1] - _xs[i]);
            m += (bi - ai) * (_p[i] + t * (_p[i + 1] - _p[i]));
        }
        return m / _Z;
    }

private:
    std::vector<double> _xs, _p, _cum;
    double _Z = 0.0;
};

class BisectionSampler {
public:
    // f must not depend on the current value of the variable, so that the
    // sampler is the same before and after a move of that variable and the
    // reverse proposal probability can be read from it.
    template <class F>
    void build(F&& fn, const BisectArgs& args, double beta, double delta) {
        _fc.clear();
        _nevals = 0;
        _delta = delta;
        auto f = [&](double x) -> double {
            auto it = _fc.find(x);
            if (it != _fc.end()) return it->second;
            double fx = fn(x);
            // a value that is not allowed has no density, and must not turn
            // the arithmetic of the search into NaN
            if (!std::isfinite(fx)) fx = 1e100;
            ++_nevals;
            _fc[x] = fx;
            return fx;
        };
        _k_lo = std::isinf(args.min_bound) ? std::numeric_limits<long long>::min()
                                           : static_cast<long long>(std::ceil(args.min_bound / delta));
        _k_hi = std::isinf(args.max_bound) ? std::numeric_limits<long long>::max()
                                           : static_cast<long long>(std::floor(args.max_bound / delta));
        if (args.min_bound == args.max_bound) {
            f(args.min_bound);
        } else {
            // the initial range does not depend on the current value
            // (graph-tool's reversible = true)
            double xmin = std::isinf(args.min_bound) ? -1.0 : args.min_bound;
            double xmax = std::isinf(args.max_bound) ? 1.0 : args.max_bound;
            if (!(xmin < xmax)) {
                // one finite bound beyond the default end of the other side
                if (std::isinf(args.max_bound)) xmax = xmin + 1.0;
                else xmin = xmax - 1.0;
            }
            size_t it = 0;
            double nx;
            do {
                double fx;
                std::tie(nx, fx) = brent(f, xmin, xmax, args.tol);
                if (f(xmin) < fx) { nx = xmin; fx = f(xmin); }
                if (f(xmax) < fx) { nx = xmax; fx = f(xmax); }
            } while (differ(f(xmin), f(xmax)) && update_bounds(args, nx, xmin, xmax) &&
                     (++it < args.nmax_extend));
        }
        _seg.build(_fc, beta);
    }

    size_t nevals() const { return _nevals; }
    const SegSampler& seg() const { return _seg; }
    double draw(Rng& rng) const { return _seg.sample(rng); }

    // the grid cell of a draw: the nearest multiple of delta within the bounds
    long long cell_of(double x) const {
        double kx = std::floor(x / _delta + 0.5);
        long long k = (kx < -4e18) ? -4000000000000000000LL
                    : (kx > 4e18) ? 4000000000000000000LL : static_cast<long long>(kx);
        return std::min(std::max(k, _k_lo), _k_hi);
    }
    long long sample_cell(Rng& rng) const { return cell_of(_seg.sample(rng)); }

    // the probability that sample_cell() gives k: the mass of the draws that
    // are rounded to it (the cells at the bounds take everything beyond)
    double cell_prob(long long k) const {
        if (k < _k_lo || k > _k_hi) return 0.0;
        double a = (k <= _k_lo) ? -INF : (static_cast<double>(k) - 0.5) * _delta;
        double b = (k >= _k_hi) ? INF : (static_cast<double>(k) + 0.5) * _delta;
        return _seg.mass(a, b);
    }

private:
    std::map<double, double> _fc;  // the evaluated points
    SegSampler _seg;
    size_t _nevals = 0;
    double _delta = 1.0;
    long long _k_lo = 0, _k_hi = 0;

    static bool differ(double a, double b) {
        // more than three units in the last place apart
        double m = std::min(std::abs(a), std::abs(b));
        return std::abs(a - b) > 3.0 * std::numeric_limits<double>::epsilon() * m;
    }

    // Brent's minimization without derivatives, as in Boost.Math's
    // brent_find_minima(), which graph-tool calls
    template <class F>
    static std::pair<double, double> brent(F& f, double min, double max, double tol) {
        int bits = static_cast<int>(std::ceil(1.0 - std::log2(tol)));
        bits = std::min(std::numeric_limits<double>::digits / 2, bits);
        const double tolerance = std::ldexp(1.0, 1 - bits);
        const double golden = 0.3819660;
        double x, w, v, u, delta = 0.0, delta2 = 0.0, fu, fv, fw, fx, mid, fract1, fract2;
        x = w = v = max;
        fw = fv = fx = f(x);
        for (int count = 0; count < 500; ++count) {
            mid = (min + max) / 2;
            fract1 = tolerance * std::abs(x) + tolerance / 4;
            fract2 = 2 * fract1;
            if (std::abs(x - mid) <= (fract2 - (max - min) / 2)) break;
            if (std::abs(delta2) > fract1) {
                double r = (x - w) * (fx - fv);
                double q = (x - v) * (fx - fw);
                double p = (x - v) * q - (x - w) * r;
                q = 2 * (q - r);
                if (q > 0) p = -p;
                q = std::abs(q);
                double td = delta2;
                delta2 = delta;
                if ((std::abs(p) >= std::abs(q * td / 2)) || (p <= q * (min - x)) ||
                    (p >= q * (max - x))) {
                    delta2 = (x >= mid) ? min - x : max - x;
                    delta = golden * delta2;
                } else {
                    delta = p / q;
                    u = x + delta;
                    if (((u - min) < fract2) || ((max - u) < fract2)) {
                        delta = (mid - x) < 0 ? -std::abs(fract1) : std::abs(fract1);
                    }
                }
            } else {
                delta2 = (x >= mid) ? min - x : max - x;
                delta = golden * delta2;
            }
            u = (std::abs(delta) >= fract1) ? (x + delta)
                : (delta > 0 ? (x + std::abs(fract1)) : (x - std::abs(fract1)));
            fu = f(u);
            if (fu <= fx) {
                if (u >= x) min = x;
                else max = x;
                v = w; w = x; x = u;
                fv = fw; fw = fx; fx = fu;
            } else {
                if (u < x) min = u;
                else max = u;
                if ((fu <= fw) || (w == x)) {
                    v = w; w = u;
                    fv = fw; fw = fu;
                } else if ((fu <= fv) || (v == x) || (v == w)) {
                    v = u;
                    fv = fu;
                }
            }
        }
        return {x, fx};
    }

    // graph-tool's BisectionSampler::update_bounds(): extend a side of the
    // range if the minimum is close to it, or if f at the outermost point
    // evaluated on that side is within ftol of the minimum
    bool update_bounds(const BisectArgs& args, double nx, double& xmin, double& xmax) const {
        const double xmin0 = xmin, xmax0 = xmax;
        double w = xmax0 - xmin0;
        if (w <= 0) w = 1;
        auto close = [&](double a, double b) {
            return std::abs(a - b) < std::max(2 * args.tol, (xmax0 - xmin0) / 10);
        };
        if (nx < xmin) xmin = nx;
        if (nx > xmax) xmax = nx;
        double f_min = INF;
        for (const auto& [x, fx] : _fc) f_min = std::min(f_min, fx);
        if (close(nx, xmin) || _fc.begin()->second - f_min < args.ftol) {
            if (xmin < 0) xmin *= 10;
            else if (args.min_bound < 0 && xmin <= w) xmin -= w;
            else xmin /= 10;
            xmin = std::max(xmin, args.min_bound);
        }
        if (close(nx, xmax) || _fc.rbegin()->second - f_min < args.ftol) {
            if (xmax > 0) xmax *= 10;
            else if (args.max_bound > 0 && -xmax <= w) xmax += w;
            else xmax /= 10;
            xmax = std::min(xmax, args.max_bound);
        }
        return xmin != xmin0 || xmax != xmax0;
    }
};

struct PriorOpts {
    bool sbm = true;
    bool latent_edges = true;
    bool density = false;  // deprecated: the Poisson prior for the number of edges
    double aE = 1.0;
    // prior for the number of edges; the geometric one is the default of
    // graph-tool 3.9 for this state
    RgtEdgeCountPrior edge_count{RGT_EC_GEOMETRIC, 1.0, 1.0, 1.0};
    bool xdist = false;
    bool xdist_uniform = false;
    double xl1 = 1.0;
    double xdelta = 1e-8;
    std::vector<bool> tdist;
    std::vector<bool> tdist_uniform;
    std::vector<double> tl1;
    std::vector<double> tdelta;
    bool normal_prior = false;
    double normal_mu = 0.0;
    double normal_sigma = 1.0;
    // Weight on the pseudo-log-likelihood (1 = graph-tool's model). Symmetric
    // pseudo-likelihoods count each edge's evidence in both endpoint
    // conditionals, so the edge gains are twice the likelihood gains; 0.5 is
    // the composite-likelihood correction.
    double nll_weight = 1.0;
};

class DynamicsEngine {
public:
    DynamicsEngine(int model, int N, bool directed, bool self_loops,
                   int q_t, bool has_zero, bool exposed, bool positive, double pslack,
                   double xmin, double xmax,
                   const std::vector<double>& tmin, const std::vector<double>& tmax,
                   bool dc, bool dist, size_t q_max, int sbm_levels)
        : _model(model), _N(N), _directed(directed), _self_loops(self_loops),
          _q_t(q_t), _has_zero(has_zero), _exposed(exposed),
          _positive(positive), _pslack(pslack),
          _xmin(xmin), _xmax(xmax), _tmin(tmin), _tmax(tmax),
          _prior(N, directed, dc, dist, q_max, sbm_levels),
          _adj_in(N), _adj_out(directed ? N : 0),
          _abs_deg(N, 0.0),
          _theta(N, std::vector<double>(q_t, 0.0)),
          _node_nll(N, 0.0) {
        if (directed) _M_dyads = self_loops ? int64_t(N) * N : int64_t(N) * (N - 1);
        else _M_dyads = self_loops ? int64_t(N) * (N + 1) / 2 : int64_t(N) * (N - 1) / 2;
    }

    int N() const { return _N; }
    int model() const { return _model; }
    int q_t() const { return _q_t; }
    bool directed() const { return _directed; }
    bool self_loops() const { return _self_loops; }
    int64_t M_dyads() const { return _M_dyads; }
    DynBlockPrior& prior() { return _prior; }
    const DynBlockPrior& prior() const { return _prior; }
    const gt_hash_map<uint64_t, double>& weights() const { return _x; }
    void set_nll_weight(double w) {
        if (!(w > 0.0) || !std::isfinite(w)) Rcpp::stop("pl_weight must be a positive number");
        if (w != _nll_weight) {
            _nll_weight = w;
            recompute_all_fields_and_nll();
        }
    }
    double nll_weight() const { return _nll_weight; }

    const std::vector<std::vector<double>>& theta() const { return _theta; }

    uint64_t key(int u, int v) const {
        if (!_directed && u > v) std::swap(u, v);
        return pair_key(u, v);
    }

    bool valid_dyad(int u, int v) const {
        if (u < 0 || u >= _N || v < 0 || v >= _N) return false;
        if (!_self_loops && u == v) return false;
        return true;
    }

    double get_x(int u, int v) const {
        auto it = _x.find(key(u, v));
        return it == _x.end() ? 0.0 : it->second;
    }

    bool has_edge(int u, int v) const {
        return _x.find(key(u, v)) != _x.end();
    }

    // Load data from list of N x M_c matrices (supports single matrix or multiple cascades)
    void set_data(const Rcpp::List& s_list, const Rcpp::NumericMatrix& f_mat) {
        _f_q = f_mat.nrow();
        _f.assign(_f_q * _f_q, 0.0);
        for (int r = 0; r < _f_q; ++r)
            for (int c = 0; c < _f_q; ++c)
                _f[r * _f_q + c] = f_mat(r, c);

        bool ts = is_time_series_model(_model);
        _M = 0;
        for (R_xlen_t c = 0; c < s_list.size(); ++c) {
            Rcpp::NumericMatrix sm = s_list[c];
            if (sm.nrow() != _N) Rcpp::stop("Data matrix nrow must equal N.");
            int mc = sm.ncol();
            if (ts) _M += std::max(0, mc - 1);
            else _M += mc;
        }
        _s_prev.assign(static_cast<size_t>(_N) * _M, 0.0);
        _s_next.assign(static_cast<size_t>(_N) * _M, 0.0);
        if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            _si_prev.assign(static_cast<size_t>(_N) * _M, 0);
            _si_next.assign(static_cast<size_t>(_N) * _M, 0);
        }

        int pos = 0;
        for (R_xlen_t c = 0; c < s_list.size(); ++c) {
            Rcpp::NumericMatrix sm = s_list[c];
            int mc = sm.ncol();
            if (ts) {
                for (int t = 0; t + 1 < mc; ++t) {
                    for (int i = 0; i < _N; ++i) {
                        double sp = sm(i, t), sn = sm(i, t + 1);
                        _s_prev[static_cast<size_t>(i) * _M + pos] = sp;
                        _s_next[static_cast<size_t>(i) * _M + pos] = sn;
                        if (!_si_prev.empty()) {
                            _si_prev[static_cast<size_t>(i) * _M + pos] = static_cast<int>(sp);
                            _si_next[static_cast<size_t>(i) * _M + pos] = static_cast<int>(sn);
                        }
                    }
                    ++pos;
                }
            } else {
                for (int t = 0; t < mc; ++t) {
                    for (int i = 0; i < _N; ++i) {
                        double sv = sm(i, t);
                        _s_prev[static_cast<size_t>(i) * _M + pos] = sv;
                        _s_next[static_cast<size_t>(i) * _M + pos] = sv;
                        if (!_si_prev.empty()) {
                            _si_prev[static_cast<size_t>(i) * _M + pos] = static_cast<int>(sv);
                            _si_next[static_cast<size_t>(i) * _M + pos] = static_cast<int>(sv);
                        }
                    }
                    ++pos;
                }
            }
        }
        // Auto-enable O(deg) Gram sufficient statistics for large-M Gaussian cohorts
        if (_model == DYN_PSEUDO_NORMAL && _N <= 4000 && _M >= 64) {
            _use_gram = true;
            _M_eff = static_cast<double>(_M);
            _G.assign(static_cast<size_t>(_N) * _N, 0.0);
            _s_sum.assign(_N, 0.0);
            _pn_C.assign(_N, 0.0);
            _pn_D.assign(_N, 0.0);
            _pn_H.assign(_N, 0.0);
            for (int i = 0; i < _N; ++i) {
                const double* si = &_s_prev[static_cast<size_t>(i) * _M];
                double sum = 0.0;
                for (int m = 0; m < _M; ++m) sum += si[m];
                _s_sum[i] = sum;
            }
            rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
                for (size_t ii = lo; ii < hi; ++ii) {
                    int i = static_cast<int>(ii);
                    const double* si = &_s_prev[static_cast<size_t>(i) * _M];
                    for (int j = i; j < _N; ++j) {
                        const double* sj = &_s_prev[static_cast<size_t>(j) * _M];
                        double dot = 0.0;
                        for (int m = 0; m < _M; ++m) dot += si[m] * sj[m];
                        _G[static_cast<size_t>(i) * _N + j] = dot;
                        _G[static_cast<size_t>(j) * _N + i] = dot;
                    }
                }
            });
        }
    }

    // Load sufficient statistics directly from an N x N covariance matrix, mean vector, and n_eff
    void set_gram(const Rcpp::NumericMatrix& cov_mat, double n_eff,
                  const Rcpp::NumericVector& mean_vec) {
        if (cov_mat.nrow() != _N || cov_mat.ncol() != _N) {
            Rcpp::stop("cov matrix dimensions must equal N x N.");
        }
        if (mean_vec.size() != _N) {
            Rcpp::stop("mean vector length must equal N.");
        }
        if (!std::isfinite(n_eff) || n_eff <= 0.0) {
            Rcpp::stop("n_eff must be a positive finite number.");
        }
        _use_gram = true;
        _M_eff = n_eff;
        _M = std::max(1, static_cast<int>(std::llround(n_eff)));
        _G.resize(static_cast<size_t>(_N) * _N);
        _s_sum.resize(_N);
        _pn_C.assign(_N, 0.0);
        _pn_D.assign(_N, 0.0);
        _pn_H.assign(_N, 0.0);
        for (int i = 0; i < _N; ++i) {
            _s_sum[i] = n_eff * mean_vec[i];
            for (int j = 0; j < _N; ++j) {
                _G[static_cast<size_t>(i) * _N + j] =
                    n_eff * (cov_mat(i, j) + mean_vec[i] * mean_vec[j]);
            }
        }
    }

    void init_state(const std::vector<std::tuple<int, int, double>>& init_edges,
                    const std::vector<std::vector<double>>& theta_init,
                    const std::vector<std::vector<int>>& bs) {
        _x.clear();
        for (int i = 0; i < _N; ++i) {
            _adj_in[i].clear();
            if (_directed) _adj_out[i].clear();
            _abs_deg[i] = 0.0;
        }
        std::vector<std::tuple<int, int, long>> sbm_edges;
        sbm_edges.reserve(init_edges.size());
        for (const auto& [u0, v0, w] : init_edges) {
            if (!valid_dyad(u0, v0)) continue;
            int u = u0, v = v0;
            if (!_directed && u > v) std::swap(u, v);
            uint64_t k = pair_key(u, v);
            if (_x.find(k) != _x.end()) continue;
            _x[k] = w;
            sbm_edges.emplace_back(u, v, 1L);
            if (_directed) {
                _adj_in[v][u] = w;
                _adj_out[u][v] = w;
                _abs_deg[v] += std::abs(w);
            } else {
                _adj_in[u][v] = w;
                _abs_deg[u] += std::abs(w);
                if (u != v) {
                    _adj_in[v][u] = w;
                    _abs_deg[v] += std::abs(w);
                }
            }
        }
        _theta = theta_init;
        _prior.init(sbm_edges, bs);
        _x_hist.clear();
        _t_hist.clear();
        rebuild_active();
        recompute_all_fields_and_nll();
    }

    void ensure_x_hist(double delta) const {
        if (!_x_hist.ready || _x_hist.delta != delta) {
            _x_hist.rebuild_from_map(delta, _x);
        }
    }

    void ensure_t_hist(int l, double delta) const {
        if (static_cast<int>(_t_hist.size()) != _q_t) {
            _t_hist.resize(_q_t);
        }
        if (!_t_hist[l].ready || _t_hist[l].delta != delta) {
            _t_hist[l].rebuild_from_theta(delta, _theta, l);
        }
    }

    void refresh_quant_hists() {
        if (_x_hist.ready) _x_hist.refresh_sum();
        for (auto& h : _t_hist) {
            if (h.ready) h.refresh_sum();
        }
    }

    void rebuild_active() {
        _active.clear();
        _active_pos.clear();
        for (const auto& [k, w] : _x) {
            _active_pos[k] = _active.size();
            _active.push_back(k);
        }
    }

    // Recompute cached fields and per-vertex NLL from scratch
    void recompute_all_fields_and_nll() {
        if (_use_gram) {
            _pn_C.assign(_N, 0.0);
            _pn_D.assign(_N, 0.0);
            _pn_H.assign(_N, 0.0);
        } else if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            _h_potts.assign(static_cast<size_t>(_N) * _f_q * _M, 0.0);
        } else {
            _h.assign(static_cast<size_t>(_N) * _M, 0.0);
        }
        _total_nll = 0.0;
        for (int i = 0; i < _N; ++i) {
            recompute_vertex_field(i);
            _node_nll[i] = compute_vertex_nll(i);
            _total_nll += _node_nll[i];
        }
    }

    double data_nll() const { return _total_nll; }

    // -ln P(E) for E distinct edges
    double geom_edge_prior(long E, const PriorOpts& opts) const {
        RgtEdgeCountPrior p = opts.edge_count;
        if (opts.density) {
            p.kind = RGT_EC_POISSON;
            p.aE = opts.aE;
        }
        return rgt_edge_count_dl(p, static_cast<double>(E), static_cast<double>(_M_dyads));
    }

    double x_prior(const PriorOpts& opts) const {
        if (opts.xdist) {
            ensure_x_hist(opts.xdelta);
            return _x_hist.nll(opts.xl1, opts.xdist_uniform, true);
        }
        double S = 0.0;
        if (opts.normal_prior) {
            double inv_s2 = 1.0 / (opts.normal_sigma * opts.normal_sigma);
            double c = std::log(opts.normal_sigma) + HALF_LOG_2PI;
            int64_t E = static_cast<int64_t>(_x.size());
            int64_t n_zero = _M_dyads - E;
            // Active edges
            for (const auto& [k, w] : _x) {
                double d = w - opts.normal_mu;
                S += 0.5 * d * d * inv_s2 + c;
            }
            if (n_zero > 0) {
                double d0 = -opts.normal_mu;
                S += static_cast<double>(n_zero) * (0.5 * d0 * d0 * inv_s2 + c);
            }
        }
        if (opts.xl1 > 0.0) {
            if (opts.sbm) {
                for (const auto& [k, w] : _x) {
                    S += opts.xl1 * (std::abs(w) - 0.5 * opts.xdelta) -
                         log_sinh_half(opts.xl1 * opts.xdelta);
                }
            } else {
                int64_t E = static_cast<int64_t>(_x.size());
                int64_t n_zero = _M_dyads - E;
                if (n_zero > 0) S += static_cast<double>(n_zero) * laplace_bin_nll(0.0, opts.xl1, opts.xdelta);
                for (const auto& [k, w] : _x) S += laplace_bin_nll(w, opts.xl1, opts.xdelta);
            }
        }
        return S;
    }

    double t_prior(const PriorOpts& opts) const {
        double S = 0.0;
        for (int l = 0; l < _q_t; ++l) {
            bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
            bool tu = (l < static_cast<int>(opts.tdist_uniform.size())) ? opts.tdist_uniform[l] : false;
            double lam = (l < static_cast<int>(opts.tl1.size())) ? opts.tl1[l] : 0.0;
            double del = (l < static_cast<int>(opts.tdelta.size())) ? opts.tdelta[l] : 1e-8;
            if (td) {
                ensure_t_hist(l, del);
                S += _t_hist[l].nll(lam, tu, false);
            } else if (lam > 0.0) {
                for (int i = 0; i < _N; ++i) S += laplace_bin_nll(_theta[i][l], lam, del);
            }
        }
        return S;
    }

    double total_entropy(const PriorOpts& opts) const {
        double S = geom_edge_prior(static_cast<long>(_x.size()), opts);
        if (opts.latent_edges) S += _total_nll;
        S += x_prior(opts);
        S += t_prior(opts);
        if (opts.sbm) S += _prior.entropy();
        return S;
    }

    // Exact incremental delta for changing edge (u, v) from current state to (present_new, w_new)
    double edge_move_dS(int u0, int v0, bool present_new, double w_new,
                        const PriorOpts& opts) {
        if (!valid_dyad(u0, v0)) return INF;
        if (present_new && (w_new < _xmin || w_new > _xmax)) return INF;
        int u = u0, v = v0;
        if (!_directed && u > v) std::swap(u, v);
        uint64_t k = pair_key(u, v);
        auto it = _x.find(k);
        bool present_old = (it != _x.end());
        double w_old = present_old ? it->second : 0.0;
        if (!present_new) w_new = 0.0;
        if (present_old == present_new && w_old == w_new) return 0.0;

        double dw = w_new - w_old;
        double dS_nll = 0.0;
        if (opts.latent_edges && dw != 0.0) {
            if (_directed) {
                // Edge u -> v only affects target v's field!
                double d_abs = std::abs(w_new) - std::abs(w_old);
                dS_nll += eval_vertex_nll_with_edge_delta(v, u, dw, d_abs) - _node_nll[v];
            } else {
                double d_abs = std::abs(w_new) - std::abs(w_old);
                dS_nll += eval_vertex_nll_with_edge_delta(u, v, dw, d_abs) - _node_nll[u];
                if (u != v) {
                    dS_nll += eval_vertex_nll_with_edge_delta(v, u, dw, d_abs) - _node_nll[v];
                }
            }
        }

        long E0 = static_cast<long>(_x.size());
        long dE = (present_new ? 1L : 0L) - (present_old ? 1L : 0L);
        double dS_geom = (dE != 0)
            ? (geom_edge_prior(E0 + dE, opts) - geom_edge_prior(E0, opts))
            : 0.0;

        double dS_sbm = (opts.sbm && dE != 0) ? _prior.edge_delta(u, v, dE, false) : 0.0;

        double dS_xp = 0.0;
        if (opts.xdist) {
            ensure_x_hist(opts.xdelta);
            double old_xp = _x_hist.nll(opts.xl1, opts.xdist_uniform, true);
            dS_xp = _x_hist.delta_nll(present_old, w_old, present_new, w_new,
                                      opts.xl1, opts.xdist_uniform, true, old_xp);
        } else {
            if (opts.normal_prior) {
                double inv_s2 = 1.0 / (opts.normal_sigma * opts.normal_sigma);
                double d0 = (present_old ? w_old : 0.0) - opts.normal_mu;
                double d1 = (present_new ? w_new : 0.0) - opts.normal_mu;
                dS_xp += 0.5 * (d1 * d1 - d0 * d0) * inv_s2;
            }
            if (opts.xl1 > 0.0) {
                if (opts.sbm) {
                    double old_l = present_old
                        ? (opts.xl1 * (std::abs(w_old) - 0.5 * opts.xdelta) - log_sinh_half(opts.xl1 * opts.xdelta))
                        : 0.0;
                    double new_l = present_new
                        ? (opts.xl1 * (std::abs(w_new) - 0.5 * opts.xdelta) - log_sinh_half(opts.xl1 * opts.xdelta))
                        : 0.0;
                    dS_xp += (new_l - old_l);
                } else {
                    double old_l = laplace_bin_nll(present_old ? w_old : 0.0, opts.xl1, opts.xdelta);
                    double new_l = laplace_bin_nll(present_new ? w_new : 0.0, opts.xl1, opts.xdelta);
                    dS_xp += (new_l - old_l);
                }
            }
        }
        return dS_nll + dS_geom + dS_sbm + dS_xp;
    }

    void apply_edge_move(int u0, int v0, bool present_new, double w_new, const PriorOpts& opts) {
        int u = u0, v = v0;
        if (!_directed && u > v) std::swap(u, v);
        uint64_t k = pair_key(u, v);
        auto it = _x.find(k);
        bool present_old = (it != _x.end());
        double w_old = present_old ? it->second : 0.0;
        if (!present_new) w_new = 0.0;
        if (present_old == present_new && w_old == w_new) return;

        double dw = w_new - w_old;
        double d_abs = std::abs(w_new) - std::abs(w_old);
        long dE = (present_new ? 1L : 0L) - (present_old ? 1L : 0L);

        if (present_new) {
            _x[k] = w_new;
            if (!present_old) active_insert(k);
            if (_directed) {
                _adj_in[v][u] = w_new;
                _adj_out[u][v] = w_new;
                _abs_deg[v] += d_abs;
            } else {
                _adj_in[u][v] = w_new;
                _abs_deg[u] += d_abs;
                if (u != v) {
                    _adj_in[v][u] = w_new;
                    _abs_deg[v] += d_abs;
                }
            }
        } else {
            _x.erase(it);
            active_erase(k);
            if (_directed) {
                _adj_in[v].erase(u);
                _adj_out[u].erase(v);
                _abs_deg[v] += d_abs;
            } else {
                _adj_in[u].erase(v);
                _abs_deg[u] += d_abs;
                if (u != v) {
                    _adj_in[v].erase(u);
                    _abs_deg[v] += d_abs;
                }
            }
        }

        if (dw != 0.0) {
            if (_directed) {
                apply_vertex_field_delta(v, u, dw);
                double nll_new = compute_vertex_nll(v);
                _total_nll += (nll_new - _node_nll[v]);
                _node_nll[v] = nll_new;
            } else {
                apply_vertex_field_delta(u, v, dw);
                double nll_u = compute_vertex_nll(u);
                _total_nll += (nll_u - _node_nll[u]);
                _node_nll[u] = nll_u;
                if (u != v) {
                    apply_vertex_field_delta(v, u, dw);
                    double nll_v = compute_vertex_nll(v);
                    _total_nll += (nll_v - _node_nll[v]);
                    _node_nll[v] = nll_v;
                }
            }
        }

        if (dE != 0) _prior.edge_delta(u, v, dE, true);
        if (_x_hist.ready) _x_hist.apply(present_old, w_old, present_new, w_new);
    }

    // Exact incremental delta for updating node i's parameter theta[i][l] -> t_new
    double theta_move_dS(int i, int l, double t_new, const PriorOpts& opts) {
        if (i < 0 || i >= _N || l < 0 || l >= _q_t) return INF;
        if (t_new < _tmin[l] || t_new > _tmax[l]) return INF;
        double t_old = _theta[i][l];
        if (t_new == t_old) return 0.0;

        double dS_nll = 0.0;
        if (opts.latent_edges) {
            _theta[i][l] = t_new;
            double nll_new = compute_vertex_nll(i);
            _theta[i][l] = t_old;
            dS_nll = nll_new - _node_nll[i];
        }

        double dS_tp = 0.0;
        bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
        bool tu = (l < static_cast<int>(opts.tdist_uniform.size())) ? opts.tdist_uniform[l] : false;
        double lam = (l < static_cast<int>(opts.tl1.size())) ? opts.tl1[l] : 0.0;
        double del = (l < static_cast<int>(opts.tdelta.size())) ? opts.tdelta[l] : 1e-8;
        if (td) {
            ensure_t_hist(l, del);
            double old_tp = _t_hist[l].nll(lam, tu, false);
            dS_tp = _t_hist[l].delta_nll(true, t_old, true, t_new, lam, tu, false, old_tp);
        } else if (lam > 0.0) {
            dS_tp = laplace_bin_nll(t_new, lam, del) - laplace_bin_nll(t_old, lam, del);
        }
        return dS_nll + dS_tp;
    }

    void apply_theta_move(int i, int l, double t_new) {
        double t_old = _theta[i][l];
        if (t_old == t_new) return;
        _theta[i][l] = t_new;
        if (static_cast<size_t>(l) < _t_hist.size() && _t_hist[l].ready) {
            _t_hist[l].apply(true, t_old, true, t_new);
        }
        double nll_new = compute_vertex_nll(i);
        _total_nll += (nll_new - _node_nll[i]);
        _node_nll[i] = nll_new;
    }

    // The part of the description length that depends on the weight w of
    // the dyad (u, v) and varies smoothly with it: the data term and the
    // weight prior without the histogram (graph-tool's bisect_x_init()).
    // It is the function of the bisection sampler, and is called between
    // exclude_edge() and restore_edge(), when the fields of the end nodes
    // hold every edge but this one.
    double edge_cond_S(int u0, int v0, double w, const PriorOpts& opts) const {
        int u = u0, v = v0;
        if (!_directed && u > v) std::swap(u, v);
        double a = std::abs(w);
        double S = 0.0;
        if (opts.latent_edges) {
            if (_directed) {
                S += eval_vertex_nll_with_edge_delta(v, u, w, a);
            } else {
                S += eval_vertex_nll_with_edge_delta(u, v, w, a);
                if (u != v) S += eval_vertex_nll_with_edge_delta(v, u, w, a);
            }
        }
        if (!opts.xdist) {
            if (opts.normal_prior) {
                double d = (w - opts.normal_mu) / opts.normal_sigma;
                S += 0.5 * d * d;
            }
            if (opts.xl1 > 0.0) S += opts.xl1 * a;
        }
        return S;
    }

    // The cached fields of the end nodes carry the rounding of every change
    // made to them, so the same weights reached by different moves give
    // fields that differ in the last bits, and a search over a function of
    // those fields can then take a different path. The bisection sampler of
    // a dyad must be the same before and after the dyad's weight changes
    // (its reverse proposal probability is read from the sampler built
    // before the move), so its function is evaluated on fields that are
    // recomputed from the other edges alone, summed in the order of their
    // nodes: the same bits whatever the dyad holds and however the state
    // was reached. exclude_edge() sets these fields and restore_edge() puts
    // the cached ones back.
    struct ExcludedNode {
        int i = -1;
        gt_hash_map<int, double> adj;
        std::vector<double> field;
        double abs_deg = 0.0;
    };
    struct ExcludedEdge {
        ExcludedNode a, b;
    };

    void exclude_node(int i, int nbr, ExcludedNode& sv) {
        sv.i = i;
        sv.abs_deg = _abs_deg[i];
        if (_use_gram) {
            sv.field = {_pn_C[i], _pn_D[i], _pn_H[i]};
        } else if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            const double* hi = &_h_potts[static_cast<size_t>(i) * _f_q * _M];
            sv.field.assign(hi, hi + static_cast<size_t>(_f_q) * _M);
        } else {
            const double* hi = &_h[static_cast<size_t>(i) * _M];
            sv.field.assign(hi, hi + _M);
        }
        std::vector<std::pair<int, double>> nb;
        nb.reserve(_adj_in[i].size());
        for (const auto& [k, w] : _adj_in[i]) {
            if (k != nbr) nb.emplace_back(k, w);
        }
        std::sort(nb.begin(), nb.end());
        sv.adj = std::move(_adj_in[i]);
        // a new map filled in the order of the nodes is iterated in the
        // same order whatever the history of the one it replaces
        gt_hash_map<int, double> fresh;
        double ad = 0.0;
        for (const auto& [k, w] : nb) {
            fresh.emplace(k, w);
            ad += std::abs(w);
        }
        _adj_in[i] = std::move(fresh);
        _abs_deg[i] = ad;
        recompute_vertex_field(i);
    }

    void restore_node(ExcludedNode& sv) {
        int i = sv.i;
        if (i < 0) return;
        _adj_in[i] = std::move(sv.adj);
        _abs_deg[i] = sv.abs_deg;
        if (_use_gram) {
            _pn_C[i] = sv.field[0];
            _pn_D[i] = sv.field[1];
            _pn_H[i] = sv.field[2];
        } else if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            std::copy(sv.field.begin(), sv.field.end(),
                      &_h_potts[static_cast<size_t>(i) * _f_q * _M]);
        } else {
            std::copy(sv.field.begin(), sv.field.end(), &_h[static_cast<size_t>(i) * _M]);
        }
        sv.i = -1;
    }

    void exclude_edge(int u0, int v0, ExcludedEdge& ex) {
        int u = u0, v = v0;
        if (!_directed && u > v) std::swap(u, v);
        if (_directed) {
            exclude_node(v, u, ex.a);
        } else {
            exclude_node(u, v, ex.a);
            if (u != v) exclude_node(v, u, ex.b);
        }
    }

    void restore_edge(ExcludedEdge& ex) {
        restore_node(ex.a);
        restore_node(ex.b);
    }

    // The same for the node parameter l of node i (graph-tool's
    // bisect_t_init()).
    double theta_cond_S(int i, int l, double t, const PriorOpts& opts) {
        double S = 0.0;
        if (opts.latent_edges) {
            double t_old = _theta[i][l];
            _theta[i][l] = t;
            S += compute_vertex_nll(i);
            _theta[i][l] = t_old;
        }
        bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
        double lam = (l < static_cast<int>(opts.tl1.size())) ? opts.tl1[l] : 0.0;
        if (!td && lam > 0.0) S += lam * std::abs(t);
        return S;
    }

    // Fast exact O(1)/O(log K)-per-eval 1D edge optimizer for undirected Gram PseudoNormal
    double optimize_edge_weight_pn_gram(int u, int v, const PriorOpts& opts, double& best_dS) {
        if (u > v) std::swap(u, v);
        uint64_t k = pair_key(u, v);
        auto it = _x.find(k);
        bool present_old = (it != _x.end());
        double w_old = present_old ? it->second : 0.0;

        long E0 = static_cast<long>(_x.size());
        long dE_add = present_old ? 0L : 1L;
        double dS_geom = (dE_add != 0)
            ? (geom_edge_prior(E0 + dE_add, opts) - geom_edge_prior(E0, opts))
            : 0.0;
        double dS_sbm = (opts.sbm && dE_add != 0) ? _prior.edge_delta(u, v, dE_add, false) : 0.0;
        double dS_struct = dS_geom + dS_sbm;

        double th0_u_base = _theta[u][0], mu_u = _theta[u][1];
        double th0_v_base = _theta[v][0], mu_v = _theta[v][1];
        double G_uu = _G[static_cast<size_t>(u) * _N + u];
        double G_vv = _G[static_cast<size_t>(v) * _N + v];
        double G_uv = _G[static_cast<size_t>(u) * _N + v];
        double quad_u = G_uu - 2.0 * mu_u * _s_sum[u] + _M_eff * mu_u * mu_u;
        double quad_v = G_vv - 2.0 * mu_v * _s_sum[v] + _M_eff * mu_v * mu_v;

        double p_uv = 0.0;
        const double* gv = &_G[static_cast<size_t>(v) * _N];
        for (const auto& [kn, wn] : _adj_in[u]) p_uv += wn * gv[kn];

        double p_vu = 0.0;
        const double* gu = &_G[static_cast<size_t>(u) * _N];
        for (const auto& [kn, wn] : _adj_in[v]) p_vu += wn * gu[kn];

        double old_xp = 0.0;
        if (opts.xdist) {
            ensure_x_hist(opts.xdelta);
            old_xp = _x_hist.nll(opts.xl1, opts.xdist_uniform, true);
        } else {
            if (opts.normal_prior) {
                double inv_s2_p = 1.0 / (opts.normal_sigma * opts.normal_sigma);
                double d0 = w_old - opts.normal_mu;
                old_xp += 0.5 * d0 * d0 * inv_s2_p;
            }
            if (opts.xl1 > 0.0) {
                if (opts.sbm) {
                    old_xp += present_old
                        ? (opts.xl1 * (std::abs(w_old) - 0.5 * opts.xdelta) - log_sinh_half(opts.xl1 * opts.xdelta))
                        : 0.0;
                } else {
                    old_xp += laplace_bin_nll(w_old, opts.xl1, opts.xdelta);
                }
            }
        }
        double inv_norm_s2 = opts.normal_prior ? (1.0 / (opts.normal_sigma * opts.normal_sigma)) : 0.0;
        double base_nll_uv = _node_nll[u] + _node_nll[v];
        double abs_old = std::abs(w_old);
        double cu_lin = G_uv - mu_u * _s_sum[v];
        double cv_lin = G_uv - mu_v * _s_sum[u];

        auto eval_w = [&](double w_new) -> double {
            if (w_new < _xmin || w_new > _xmax) return INF;
            double dw = w_new - w_old;
            double d_abs = std::abs(w_new) - abs_old;

            double th0_u = th0_u_base;
            if (_positive) {
                double k_abs = _abs_deg[u] + d_abs;
                if (k_abs > 0.0) th0_u = std::min(-0.5 * std::log(k_abs) - _pslack, th0_u);
            }
            double s2_u = std::exp(2.0 * th0_u);
            double inv_s2_u = std::exp(-2.0 * th0_u);
            double ci_u = _pn_C[u] + dw * G_uv;
            double di_u = _pn_D[u] + dw * _s_sum[v];
            double hi_u = _pn_H[u] + 2.0 * dw * p_uv + dw * dw * G_vv;
            double nll_u = 0.5 * (quad_u * inv_s2_u + 2.0 * (ci_u - mu_u * di_u) + s2_u * hi_u) +
                           _M_eff * (th0_u + HALF_LOG_2PI);

            double th0_v = th0_v_base;
            if (_positive) {
                double k_abs = _abs_deg[v] + d_abs;
                if (k_abs > 0.0) th0_v = std::min(-0.5 * std::log(k_abs) - _pslack, th0_v);
            }
            double s2_v = std::exp(2.0 * th0_v);
            double inv_s2_v = std::exp(-2.0 * th0_v);
            double ci_v = _pn_C[v] + dw * G_uv;
            double di_v = _pn_D[v] + dw * _s_sum[u];
            double hi_v = _pn_H[v] + 2.0 * dw * p_vu + dw * dw * G_uu;
            double nll_v = 0.5 * (quad_v * inv_s2_v + 2.0 * (ci_v - mu_v * di_v) + s2_v * hi_v) +
                           _M_eff * (th0_v + HALF_LOG_2PI);

            double dS_xp = 0.0;
            if (opts.xdist) {
                dS_xp = _x_hist.delta_nll(present_old, w_old, true, w_new,
                                          opts.xl1, opts.xdist_uniform, true, old_xp);
            } else {
                double new_xp = 0.0;
                if (opts.normal_prior) {
                    double d1 = w_new - opts.normal_mu;
                    new_xp += 0.5 * d1 * d1 * inv_norm_s2;
                }
                if (opts.xl1 > 0.0) {
                    if (opts.sbm) {
                        new_xp += opts.xl1 * (std::abs(w_new) - 0.5 * opts.xdelta) -
                                  log_sinh_half(opts.xl1 * opts.xdelta);
                    } else {
                        new_xp += laplace_bin_nll(w_new, opts.xl1, opts.xdelta);
                    }
                }
                dS_xp = new_xp - old_xp;
            }
            return (_nll_weight * (nll_u + nll_v) - base_nll_uv) + dS_struct + dS_xp;
        };

        // Quadratic Newton / soft-threshold proposal around w = 0
        double th0_u0 = th0_u_base, th0_v0 = th0_v_base;
        if (_positive) {
            double ku0 = _abs_deg[u] - abs_old;
            double kv0 = _abs_deg[v] - abs_old;
            if (ku0 > 0.0) th0_u0 = std::min(-0.5 * std::log(ku0) - _pslack, th0_u0);
            if (kv0 > 0.0) th0_v0 = std::min(-0.5 * std::log(kv0) - _pslack, th0_v0);
        }
        double s2_u0 = std::exp(2.0 * th0_u0), s2_v0 = std::exp(2.0 * th0_v0);
        double p_uv0 = p_uv - w_old * G_vv;
        double p_vu0 = p_vu - w_old * G_uu;
        double grad_0 = (cu_lin + s2_u0 * p_uv0) + (cv_lin + s2_v0 * p_vu0) -
                        (opts.normal_prior ? opts.normal_mu * inv_norm_s2 : 0.0);
        double hess = s2_u0 * G_vv + s2_v0 * G_uu + inv_norm_s2;

        double lo = std::max(_xmin, w_old - 2.0);
        double hi = std::min(_xmax, w_old + 2.0);
        if (std::isinf(lo) || std::isinf(hi)) {
            lo = std::max(_xmin, -5.0);
            hi = std::min(_xmax, 5.0);
        }

        double best_w = (w_old != 0.0) ? w_old : 0.5 * (lo + hi);
        best_dS = eval_w(best_w);

        auto try_pt = [&](double wg) {
            if (wg == 0.0 || wg < _xmin || wg > _xmax) return;
            double d = eval_w(wg);
            if (d < best_dS) { best_dS = d; best_w = wg; }
        };
        int n_grid = 9;
        for (int g = 0; g <= n_grid; ++g) {
            try_pt(lo + (hi - lo) * static_cast<double>(g) / static_cast<double>(n_grid));
        }
        // Only jump outside [lo, hi] if Newton/proximal step leaves the local bracket
        bool used_ext = false;
        if (hess > 1e-12) {
            double w_ext = -grad_0 / hess;
            if (opts.xl1 > 0.0) {
                double g_sh = std::abs(grad_0) - opts.xl1;
                if (g_sh > 0.0) w_ext = (grad_0 > 0.0 ? -g_sh : g_sh) / hess;
            }
            if ((w_ext < lo || w_ext > hi) && w_ext >= _xmin && w_ext <= _xmax && w_ext != 0.0) {
                double d_ext = eval_w(w_ext);
                if (d_ext < best_dS) {
                    best_dS = d_ext;
                    best_w = w_ext;
                    used_ext = true;
                }
            }
        }

        double step = (hi - lo) / static_cast<double>(n_grid);
        double a = used_ext ? std::max(_xmin, best_w - step) : std::max(_xmin, best_w - step);
        double b = used_ext ? std::min(_xmax, best_w + step) : std::min(_xmax, best_w + step);
        constexpr double gr = 0.6180339887498948482;
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        double fc = eval_w(c);
        double fd = eval_w(d);
        for (int it = 0; it < 18; ++it) {
            if (fc < fd) {
                b = d; d = c; fd = fc;
                c = b - gr * (b - a);
                fc = eval_w(c);
            } else {
                a = c; c = d; fc = fd;
                d = a + gr * (b - a);
                fd = eval_w(d);
            }
        }
        double mid = 0.5 * (a + b);
        double fmid = eval_w(mid);
        if (fmid < best_dS) { best_dS = fmid; best_w = mid; }
        return best_w;
    }

    // 1D golden-section minimization on [lo, hi] for edge weight (u, v) or node theta(i, l)
    double optimize_edge_weight(int u, int v, const PriorOpts& opts, double& best_dS) {
        if (_model == DYN_PSEUDO_NORMAL && _use_gram && !_directed && u != v) {
            return optimize_edge_weight_pn_gram(u, v, opts, best_dS);
        }
        double w0 = get_x(u, v);
        // Bracket search around w0 (or around 0 if adding new edge)
        double lo = std::max(_xmin, w0 - 2.0);
        double hi = std::min(_xmax, w0 + 2.0);
        if (_model == DYN_EPIDEMICS) {
            lo = std::max(_xmin, -6.0);
            hi = std::min(_xmax, -1e-4);
        } else if (std::isinf(lo) || std::isinf(hi)) {
            lo = std::max(_xmin, -5.0);
            hi = std::min(_xmax, 5.0);
        }
        // Quick coarse scan over 9 points to bracket basin cleanly
        double best_w = (w0 != 0.0) ? w0 : 0.5 * (lo + hi);
        best_dS = edge_move_dS(u, v, true, best_w, opts);
        int n_grid = 9;
        int best_g = -1;
        for (int g = 0; g <= n_grid; ++g) {
            double wg = lo + (hi - lo) * static_cast<double>(g) / static_cast<double>(n_grid);
            if (wg == 0.0) continue;
            double d = edge_move_dS(u, v, true, wg, opts);
            if (d < best_dS) { best_dS = d; best_w = wg; best_g = g; }
        }
        double step = (hi - lo) / static_cast<double>(n_grid);
        // The window is +-2 around the current weight, which is only a few
        // grid steps on unscaled data. When the best point is on its edge,
        // expand geometrically outwards while the objective keeps improving,
        // so a weight can reach its optimum in one sweep at any scale.
        if (_model != DYN_EPIDEMICS && (best_g == 0 || best_g == n_grid)) {
            double dir = (best_g == 0) ? -1.0 : 1.0;
            double width = hi - lo;
            for (int it = 0; it < 30; ++it) {
                double wt = best_w + dir * width;
                if (wt < _xmin || wt > _xmax || wt == 0.0) break;
                double d = edge_move_dS(u, v, true, wt, opts);
                if (!(d < best_dS)) break;
                best_dS = d;
                best_w = wt;
                width *= 2.0;
                step = width;  // the bracket reaches the first point that did not improve
            }
        }
        double a = std::max(_xmin, best_w - step);
        double b = std::min(_xmax, best_w + step);
        constexpr double gr = 0.6180339887498948482;
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        double fc = edge_move_dS(u, v, true, c, opts);
        double fd = edge_move_dS(u, v, true, d, opts);
        for (int it = 0; it < 18; ++it) {
            if (fc < fd) {
                b = d; d = c; fd = fc;
                c = b - gr * (b - a);
                fc = edge_move_dS(u, v, true, c, opts);
            } else {
                a = c; c = d; fc = fd;
                d = a + gr * (b - a);
                fd = edge_move_dS(u, v, true, d, opts);
            }
        }
        double mid = 0.5 * (a + b);
        double fmid = edge_move_dS(u, v, true, mid, opts);
        if (fmid < best_dS) { best_dS = fmid; best_w = mid; }
        return best_w;
    }

    double optimize_theta_val(int i, int l, const PriorOpts& opts, double& best_dS) {
        double t0 = _theta[i][l];
        double lo = std::max(_tmin[l], t0 - 2.0);
        double hi = std::min(_tmax[l], t0 + 2.0);
        if (_model == DYN_EPIDEMICS) {
            lo = std::max(_tmin[l], -12.0);
            hi = std::min(_tmax[l], -1e-4);
        }
        double best_t = t0;
        best_dS = 0.0;
        int n_grid = 8;
        int best_g = -1;
        for (int g = 0; g <= n_grid; ++g) {
            double tg = lo + (hi - lo) * static_cast<double>(g) / static_cast<double>(n_grid);
            double d = theta_move_dS(i, l, tg, opts);
            if (d < best_dS) { best_dS = d; best_t = tg; best_g = g; }
        }
        double step = (hi - lo) / static_cast<double>(n_grid);
        // As for edge weights: theta (e.g. a log scale) shifts with the units of
        // the data, so expand past the +-2 window while the objective improves.
        if (_model != DYN_EPIDEMICS && (best_g == 0 || best_g == n_grid)) {
            double dir = (best_g == 0) ? -1.0 : 1.0;
            double width = hi - lo;
            for (int it = 0; it < 30; ++it) {
                double tt = best_t + dir * width;
                if (tt < _tmin[l] || tt > _tmax[l]) break;
                double d = theta_move_dS(i, l, tt, opts);
                if (!(d < best_dS)) break;
                best_dS = d;
                best_t = tt;
                width *= 2.0;
                step = width;
            }
        }
        double a = std::max(_tmin[l], best_t - step);
        double b = std::min(_tmax[l], best_t + step);
        constexpr double gr = 0.6180339887498948482;
        double c = b - gr * (b - a);
        double d = a + gr * (b - a);
        double fc = theta_move_dS(i, l, c, opts);
        double fd = theta_move_dS(i, l, d, opts);
        for (int it = 0; it < 16; ++it) {
            if (fc < fd) {
                b = d; d = c; fd = fc;
                c = b - gr * (b - a);
                fc = theta_move_dS(i, l, c, opts);
            } else {
                a = c; c = d; fc = fd;
                d = a + gr * (b - a);
                fd = theta_move_dS(i, l, d, opts);
            }
        }
        double mid = 0.5 * (a + b);
        double fmid = theta_move_dS(i, l, mid, opts);
        if (fmid < best_dS) { best_dS = fmid; best_t = mid; }
        return best_t;
    }

    // Build top-k candidate dyads using fast empirical correlation screening
    std::vector<uint64_t> build_candidates(int k_per_node) const {
        std::vector<uint64_t> cands;
        if (_N <= 1) return cands;
        int64_t cap_all = _M_dyads;
        if (cap_all <= static_cast<int64_t>(_N) * std::max(k_per_node, 20) || _N <= 45) {
            // Enumerate all valid dyads directly for small/medium graphs
            cands.reserve(static_cast<size_t>(cap_all));
            for (int u = 0; u < _N; ++u) {
                int v_start = _directed ? 0 : u;
                for (int v = v_start; v < _N; ++v) {
                    if (!_self_loops && u == v) continue;
                    cands.push_back(key(u, v));
                }
            }
            return cands;
        }

        // For larger N: screen top k_per_node partners per vertex via normalized correlation
        std::vector<double> mean_p(_N, 0.0), sd_p(_N, 0.0);
        std::vector<double> mean_n(_N, 0.0), sd_n(_N, 0.0);
        if (_use_gram) {
            for (int i = 0; i < _N; ++i) {
                mean_p[i] = _s_sum[i] / _M_eff;
                double v_i = std::max(0.0, _G[static_cast<size_t>(i) * _N + i] -
                                           (_s_sum[i] * _s_sum[i]) / _M_eff);
                sd_p[i] = std::sqrt(v_i) + 1e-12;
            }
            std::vector<std::vector<int>> top_u(_N);
            int k_keep = std::min(_N - 1, std::max(4, k_per_node));
            rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
                std::vector<std::pair<double, int>> scores;
                scores.reserve(_N);
                for (size_t vi = lo; vi < hi; ++vi) {
                    int v = static_cast<int>(vi);
                    scores.clear();
                    for (int u = 0; u < _N; ++u) {
                        if (!_self_loops && u == v) continue;
                        double cov_uv = _G[static_cast<size_t>(u) * _N + v] -
                                        (_s_sum[u] * _s_sum[v]) / _M_eff;
                        double corr = std::abs(cov_uv) / (sd_p[u] * sd_p[v]);
                        scores.emplace_back(corr, u);
                    }
                    if (static_cast<int>(scores.size()) > k_keep) {
                        std::nth_element(scores.begin(), scores.begin() + k_keep, scores.end(),
                                         [](const auto& a, const auto& b) { return a.first > b.first; });
                        scores.resize(k_keep);
                    }
                    top_u[v].reserve(scores.size());
                    for (const auto& [sc, u] : scores) {
                        top_u[v].push_back(u);
                    }
                }
            });
            gt_hash_map<uint64_t, int> seen;
            for (int v = 0; v < _N; ++v) {
                for (int u : top_u[v]) {
                    uint64_t k = key(u, v);
                    if (seen.emplace(k, 1).second) cands.push_back(k);
                }
            }
            return cands;
        }
        for (int i = 0; i < _N; ++i) {
            double sp = 0.0, sn = 0.0;
            for (int m = 0; m < _M; ++m) {
                sp += _s_prev[static_cast<size_t>(i) * _M + m];
                sn += _s_next[static_cast<size_t>(i) * _M + m];
            }
            mean_p[i] = sp / std::max(1, _M);
            mean_n[i] = sn / std::max(1, _M);
            double vp = 0.0, vn = 0.0;
            for (int m = 0; m < _M; ++m) {
                double dp = _s_prev[static_cast<size_t>(i) * _M + m] - mean_p[i];
                double dn = _s_next[static_cast<size_t>(i) * _M + m] - mean_n[i];
                vp += dp * dp;
                vn += dn * dn;
            }
            sd_p[i] = std::sqrt(vp) + 1e-12;
            sd_n[i] = std::sqrt(vn) + 1e-12;
        }

        std::vector<std::vector<int>> top_u(_N);
        int k_keep = std::min(_N - 1, std::max(4, k_per_node));
        rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
            std::vector<std::pair<double, int>> scores;
            scores.reserve(_N);
            for (size_t vi = lo; vi < hi; ++vi) {
                int v = static_cast<int>(vi);
                scores.clear();
                for (int u = 0; u < _N; ++u) {
                    if (!_self_loops && u == v) continue;
                    double dot = 0.0;
                    const double* pu = &_s_prev[static_cast<size_t>(u) * _M];
                    const double* pv = &_s_next[static_cast<size_t>(v) * _M];
                    double mu = mean_p[u], mv = mean_n[v];
                    for (int m = 0; m < _M; ++m) dot += (pu[m] - mu) * (pv[m] - mv);
                    double corr = std::abs(dot) / (sd_p[u] * sd_n[v]);
                    scores.emplace_back(corr, u);
                }
                if (static_cast<int>(scores.size()) > k_keep) {
                    std::nth_element(scores.begin(), scores.begin() + k_keep, scores.end(),
                                     [](const auto& a, const auto& b) { return a.first > b.first; });
                    scores.resize(k_keep);
                }
                top_u[v].reserve(scores.size());
                for (const auto& [sc, u] : scores) {
                    top_u[v].push_back(u);
                }
            }
        });

        gt_hash_map<uint64_t, int> seen;
        for (int v = 0; v < _N; ++v) {
            for (int u : top_u[v]) {
                uint64_t k = key(u, v);
                if (seen.emplace(k, 1).second) cands.push_back(k);
            }
        }
        return cands;
    }

    // Residual-driven active-set candidate refresh (Peixoto 2024):
    // combines active edges + top-k partial residual correlation + 2-hop + block-informed pairs.
    std::vector<uint64_t> refresh_candidates(int k_per_node, Rng& rng, const PriorOpts& opts) const {
        if (_N <= 1) return std::vector<uint64_t>();
        if (_M_dyads <= static_cast<int64_t>(_N) * std::max(k_per_node, 20) || _N <= 45) {
            return build_candidates(k_per_node);
        }

        int k_keep = std::min(_N - 1, std::max(4, k_per_node));
        std::vector<std::vector<int>> top_u(_N);

        if (_model == DYN_PSEUDO_NORMAL && _use_gram) {
            std::vector<double> sd_s(_N, 1.0);
            std::vector<double> s2_v(_N, 1.0);
            for (int i = 0; i < _N; ++i) {
                double vi = std::max(0.0, _G[static_cast<size_t>(i) * _N + i] -
                                          (_s_sum[i] * _s_sum[i]) / _M_eff);
                sd_s[i] = std::sqrt(vi) + 1e-12;
                double th0 = _theta[i][0];
                if (_positive && _abs_deg[i] > 0.0) {
                    th0 = std::min(-0.5 * std::log(_abs_deg[i]) - _pslack, th0);
                }
                s2_v[i] = std::exp(2.0 * th0);
            }

            rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
                std::vector<double> p_row(_N, 0.0);
                std::vector<std::pair<double, int>> scores;
                scores.reserve(_N);
                for (size_t vi = lo; vi < hi; ++vi) {
                    int v = static_cast<int>(vi);
                    std::fill(p_row.begin(), p_row.end(), 0.0);
                    for (const auto& [k, wk] : _adj_in[v]) {
                        const double* gk = &_G[static_cast<size_t>(k) * _N];
                        for (int u = 0; u < _N; ++u) p_row[u] += wk * gk[u];
                    }
                    const double* gv = &_G[static_cast<size_t>(v) * _N];
                    double sv_sum = _s_sum[v];
                    double dv = _pn_D[v];
                    double s2 = s2_v[v];
                    scores.clear();
                    for (int u = 0; u < _N; ++u) {
                        if (!_self_loops && u == v) continue;
                        double cov_vu = gv[u] - (sv_sum * _s_sum[u]) / _M_eff;
                        double cov_pu = p_row[u] - (dv * _s_sum[u]) / _M_eff;
                        double rcov = cov_vu + s2 * cov_pu;
                        double sc = std::abs(rcov) / sd_s[u];
                        scores.emplace_back(sc, u);
                    }
                    if (static_cast<int>(scores.size()) > k_keep) {
                        std::nth_element(scores.begin(), scores.begin() + k_keep, scores.end(),
                            [](const auto& a, const auto& b) {
                                if (a.first != b.first) return a.first > b.first;
                                return a.second < b.second;
                            });
                        scores.resize(k_keep);
                    }
                    std::sort(scores.begin(), scores.end(),
                        [](const auto& a, const auto& b) {
                            if (a.first != b.first) return a.first > b.first;
                            return a.second < b.second;
                        });
                    top_u[v].reserve(scores.size());
                    for (const auto& [sc, u] : scores) top_u[v].push_back(u);
                }
            });
        } else if (_model != DYN_PSEUDO_POTTS && _model != DYN_POTTS_GLAUBER && _M > 0) {
            std::vector<double> R_norm(static_cast<size_t>(_N) * _M, 0.0);
            std::vector<double> S_norm(static_cast<size_t>(_N) * _M, 0.0);
            rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
                for (size_t ii = lo; ii < hi; ++ii) {
                    int i = static_cast<int>(ii);
                    const double* sp = &_s_prev[static_cast<size_t>(i) * _M];
                    const double* sn = &_s_next[static_cast<size_t>(i) * _M];
                    const double* hi_row = &_h[static_cast<size_t>(i) * _M];
                    double* r_row = &R_norm[static_cast<size_t>(i) * _M];
                    double* s_row = &S_norm[static_cast<size_t>(i) * _M];

                    double r_sum = 0.0, s_sum = 0.0;
                    if (_model == DYN_PSEUDO_NORMAL || _model == DYN_NORMAL_GLAUBER) {
                        double th0 = _theta[i][0];
                        if (_model == DYN_PSEUDO_NORMAL && _positive && _abs_deg[i] > 0.0) {
                            th0 = std::min(-0.5 * std::log(_abs_deg[i]) - _pslack, th0);
                        }
                        double mu = (_model == DYN_PSEUDO_NORMAL) ? _theta[i][1] : 0.0;
                        double s2 = std::exp(2.0 * th0);
                        for (int m = 0; m < _M; ++m) {
                            double rv = sn[m] - (mu - s2 * hi_row[m]);
                            r_row[m] = rv; s_row[m] = sp[m];
                            r_sum += rv; s_sum += sp[m];
                        }
                    } else if (_model == DYN_LINEAR_NORMAL) {
                        for (int m = 0; m < _M; ++m) {
                            double rv = sn[m] - sp[m] - hi_row[m];
                            r_row[m] = rv; s_row[m] = sp[m];
                            r_sum += rv; s_sum += sp[m];
                        }
                    } else if (_model == DYN_PSEUDO_ISING || _model == DYN_ISING_GLAUBER) {
                        double th = _theta[i][0];
                        for (int m = 0; m < _M; ++m) {
                            double fld = hi_row[m] + th;
                            double mean_s = _has_zero
                                ? (2.0 * std::sinh(fld) / (1.0 + 2.0 * std::cosh(fld)))
                                : std::tanh(fld);
                            double rv = sn[m] - mean_s;
                            r_row[m] = rv; s_row[m] = sp[m];
                            r_sum += rv; s_sum += sp[m];
                        }
                    } else if (_model == DYN_PSEUDO_CISING || _model == DYN_CISING_GLAUBER) {
                        double th = _theta[i][0];
                        for (int m = 0; m < _M; ++m) {
                            double fld = hi_row[m] + th;
                            double mean_s = (std::abs(fld) < 1e-4)
                                ? (fld / 3.0 - (fld * fld * fld) / 45.0)
                                : (1.0 / std::tanh(fld) - 1.0 / fld);
                            double rv = sn[m] - mean_s;
                            r_row[m] = rv; s_row[m] = sp[m];
                            r_sum += rv; s_sum += sp[m];
                        }
                    } else { // DYN_EPIDEMICS
                        double log_1m_r = log1mexp_d(_theta[i][0]);
                        double target_inf = _exposed ? -1.0 : 1.0;
                        for (int m = 0; m < _M; ++m) {
                            double rv = 0.0;
                            if (sp[m] == 0.0) {
                                double p_inf = -std::expm1(log_1m_r + hi_row[m]);
                                rv = ((sn[m] == target_inf) ? 1.0 : 0.0) - p_inf;
                            }
                            r_row[m] = rv; s_row[m] = sp[m];
                            r_sum += rv; s_sum += sp[m];
                        }
                    }
                    double r_mu = r_sum / _M, s_mu = s_sum / _M;
                    double r_n2 = 0.0, s_n2 = 0.0;
                    for (int m = 0; m < _M; ++m) {
                        r_row[m] -= r_mu; s_row[m] -= s_mu;
                        r_n2 += r_row[m] * r_row[m];
                        s_n2 += s_row[m] * s_row[m];
                    }
                    double r_inv = 1.0 / (std::sqrt(r_n2) + 1e-12);
                    double s_inv = 1.0 / (std::sqrt(s_n2) + 1e-12);
                    for (int m = 0; m < _M; ++m) {
                        r_row[m] *= r_inv;
                        s_row[m] *= s_inv;
                    }
                }
            });

            rgt_parallel::parallel_for(static_cast<size_t>(_N), 0, [&](int /*tid*/, size_t lo, size_t hi) {
                std::vector<std::pair<double, int>> scores;
                scores.reserve(_N);
                for (size_t vi = lo; vi < hi; ++vi) {
                    int v = static_cast<int>(vi);
                    const double* rv = &R_norm[static_cast<size_t>(v) * _M];
                    scores.clear();
                    for (int u = 0; u < _N; ++u) {
                        if (!_self_loops && u == v) continue;
                        const double* su = &S_norm[static_cast<size_t>(u) * _M];
                        double dot = 0.0;
                        for (int m = 0; m < _M; ++m) dot += rv[m] * su[m];
                        scores.emplace_back(std::abs(dot), u);
                    }
                    if (static_cast<int>(scores.size()) > k_keep) {
                        std::nth_element(scores.begin(), scores.begin() + k_keep, scores.end(),
                            [](const auto& a, const auto& b) {
                                if (a.first != b.first) return a.first > b.first;
                                return a.second < b.second;
                            });
                        scores.resize(k_keep);
                    }
                    std::sort(scores.begin(), scores.end(),
                        [](const auto& a, const auto& b) {
                            if (a.first != b.first) return a.first > b.first;
                            return a.second < b.second;
                        });
                    top_u[v].reserve(scores.size());
                    for (const auto& [sc, u] : scores) top_u[v].push_back(u);
                }
            });
        } else {
            return build_candidates(k_per_node);
        }

        // Source 3: 2-hop neighbors in current graph (serial, deterministic)
        std::vector<std::vector<int>> two_hop(_N);
        std::vector<int> stamp(_N, 0), cnt(_N, 0), touched;
        int cur_stamp = 0;
        int k_2hop = std::max(k_per_node, 20);
        for (int u = 0; u < _N; ++u) {
            ++cur_stamp;
            touched.clear();
            auto add_hop = [&](int mid) {
                for (const auto& [w, _w1] : _adj_in[mid]) {
                    if (!_self_loops && w == u) continue;
                    if (stamp[w] != cur_stamp) {
                        stamp[w] = cur_stamp;
                        cnt[w] = 1;
                        touched.push_back(w);
                    } else {
                        cnt[w] += 1;
                    }
                }
                if (_directed) {
                    for (const auto& [w, _w2] : _adj_out[mid]) {
                        if (!_self_loops && w == u) continue;
                        if (stamp[w] != cur_stamp) {
                            stamp[w] = cur_stamp;
                            cnt[w] = 1;
                            touched.push_back(w);
                        } else {
                            cnt[w] += 1;
                        }
                    }
                }
            };
            for (const auto& [mid, _wm] : _adj_in[u]) add_hop(mid);
            if (_directed) {
                for (const auto& [mid, _wm2] : _adj_out[u]) add_hop(mid);
            }
            if (touched.empty()) continue;
            std::vector<std::pair<int, int>> ranked;
            ranked.reserve(touched.size());
            for (int w : touched) ranked.emplace_back(cnt[w], w);
            if (static_cast<int>(ranked.size()) > k_2hop) {
                std::nth_element(ranked.begin(), ranked.begin() + k_2hop, ranked.end(),
                    [](const auto& a, const auto& b) {
                        if (a.first != b.first) return a.first > b.first;
                        return a.second < b.second;
                    });
                ranked.resize(k_2hop);
            }
            std::sort(ranked.begin(), ranked.end(),
                [](const auto& a, const auto& b) {
                    if (a.first != b.first) return a.first > b.first;
                    return a.second < b.second;
                });
            two_hop[u].reserve(ranked.size());
            for (const auto& [c, w] : ranked) two_hop[u].push_back(w);
        }

        // Merge sources deterministically: 1. Active edges, 2. Residual partners, 3. 2-hop, 4. Block exploration
        std::vector<uint64_t> cands;
        gt_hash_map<uint64_t, int> seen;
        auto push_cand = [&](int u, int v) {
            if (!valid_dyad(u, v)) return;
            uint64_t k = key(u, v);
            if (seen.emplace(k, 1).second) cands.push_back(k);
        };

        std::vector<uint64_t> act_sorted = _active;
        std::sort(act_sorted.begin(), act_sorted.end());
        for (uint64_t k : act_sorted) {
            if (seen.emplace(k, 1).second) cands.push_back(k);
        }
        for (int v = 0; v < _N; ++v) {
            for (int u : top_u[v]) push_cand(u, v);
        }
        for (int u = 0; u < _N; ++u) {
            for (int w : two_hop[u]) push_cand(u, w);
        }
        if (opts.sbm && _prior.base().B() >= 1) {
            int n_intra = std::min(4, std::max(1, k_per_node / 4));
            for (int v = 0; v < _N; ++v) {
                int g = _prior.base().group(v);
                const auto& mems = _prior.base().members(g);
                if (mems.size() > 1) {
                    for (int t = 0; t < n_intra; ++t) {
                        int u = mems[rng.index(mems.size())];
                        push_cand(u, v);
                    }
                }
                int gs = _prior.base().sample_group(v, 1.0, rng);
                const auto& gmems = _prior.base().members(gs);
                if (!gmems.empty()) {
                    int u = gmems[rng.index(gmems.size())];
                    push_cand(u, v);
                }
            }
        }
        return cands;
    }

    // Greedy MAP / coordinate-descent sweep (beta = Inf)
    void greedy_sweep(Rng& rng, const std::vector<uint64_t>& cands,
                      const PriorOpts& opts, bool update_sbm,
                      double& total_dS, size_t& nattempts, size_t& nmoves,
                      bool update_edges = true) {
        // Node parameters and edges are optimized in turn. For PseudoNormal,
        // edges go first (graph-tool's theta_first = False): fitting theta to
        // the empty graph first makes every single-edge addition look costly
        // under the quantized xdist prior, trapping the optimizer at E = 0.
        auto sweep_theta = [&]() {
            // 1. Update node parameters theta[i][l]
            std::vector<int> vord(_N);
            std::iota(vord.begin(), vord.end(), 0);
            rng.shuffle(vord);
            for (int i : vord) {
                for (int l = 0; l < _q_t; ++l) {
                    ++nattempts;
                    double best_dS = 0.0;
                    double best_t = optimize_theta_val(i, l, opts, best_dS);
                    if (best_dS < -1e-9) {
                        apply_theta_move(i, l, best_t);
                        total_dS += best_dS;
                        ++nmoves;
                    }
                }
            }
        };
        auto sweep_edges = [&]() {
            // 2. Sweep candidate dyads (add / refine / delete)
            std::vector<uint64_t> ord = cands;
            // Also ensure all currently active edges are visited
            gt_hash_map<uint64_t, int> in_ord;
            for (uint64_t k : ord) in_ord[k] = 1;
            for (uint64_t k : _active) {
                if (in_ord.find(k) == in_ord.end()) ord.push_back(k);
            }
            rng.shuffle(ord);

            // The quantized weight prior charges a one-time entry cost (graph-
            // tool's 128-nat range constant plus the discretization terms) when
            // the graph goes from 0 to 1 edge, far more than any single edge
            // gains. From an empty graph, judge the first edge without the
            // weight prior, and if the sweep ends worse than the empty graph,
            // remove everything it added: the result is never worse than
            // before, but edges that only pay off jointly can now be found.
            const bool from_empty = opts.xdist && _x.empty();
            PriorOpts opts_noxp = opts;
            opts_noxp.xdist = false;
            opts_noxp.xl1 = 0.0;
            opts_noxp.normal_prior = false;
            double sweep_dS = 0.0;

            for (uint64_t k : ord) {
                auto [u, v] = unpack_key(k);
                ++nattempts;
                bool cur_pres = has_edge(u, v);
                double dS_del = cur_pres ? edge_move_dS(u, v, false, 0.0, opts) : 0.0;
                double dS_opt = INF;
                double w_opt = optimize_edge_weight(u, v, opts, dS_opt);
                if (from_empty && _x.empty() && !cur_pres && std::isfinite(dS_opt)) {
                    double dS_rel = edge_move_dS(u, v, true, w_opt, opts_noxp);
                    if (dS_rel < -1e-9) {
                        apply_edge_move(u, v, true, w_opt, opts);
                        total_dS += dS_opt;
                        sweep_dS += dS_opt;
                        ++nmoves;
                    }
                    continue;
                }
                if (cur_pres) {
                    if (dS_del < dS_opt && dS_del < -1e-9) {
                        apply_edge_move(u, v, false, 0.0, opts);
                        total_dS += dS_del;
                        sweep_dS += dS_del;
                        ++nmoves;
                    } else if (dS_opt < -1e-9) {
                        apply_edge_move(u, v, true, w_opt, opts);
                        total_dS += dS_opt;
                        sweep_dS += dS_opt;
                        ++nmoves;
                    }
                } else {
                    if (dS_opt < -1e-9) {
                        apply_edge_move(u, v, true, w_opt, opts);
                        total_dS += dS_opt;
                        sweep_dS += dS_opt;
                        ++nmoves;
                    }
                }
            }
            if (from_empty && sweep_dS > 0.0 && !_x.empty()) {
                // Worse than the empty graph we started from: revert to it.
                std::vector<uint64_t> added;
                added.reserve(_x.size());
                for (const auto& kv : _x) added.push_back(kv.first);
                for (uint64_t key : added) {
                    auto [a_u, a_v] = unpack_key(key);
                    double d = edge_move_dS(a_u, a_v, false, 0.0, opts);
                    apply_edge_move(a_u, a_v, false, 0.0, opts);
                    total_dS += d;
                }
            }
        };
        if (_model == DYN_PSEUDO_NORMAL) {
            if (update_edges) sweep_edges();
            sweep_theta();
        } else {
            sweep_theta();
            if (update_edges) sweep_edges();
        }

        // 3. SBM partition sweep (if sbm = TRUE)
        if (opts.sbm && update_sbm && _N > 1) {
            _prior.mcmc_sweep(rng, INF, 1.0, 0.01, total_dS, nattempts, nmoves);
        }
    }

    // One step of a joint edge move: set dyad (u, v) to (present, w).
    struct EdgeOp {
        int u, v;
        bool present;
        double w;
    };

    // Apply the steps in order and return the summed change of the
    // description length. Each step is evaluated in the state the previous
    // ones left, so the sum is the exact change of the whole move even when
    // the edges share an endpoint or a weight value. `undo` receives the
    // steps that restore the state, in the order to apply them. If a step is
    // not allowed, everything is undone and Inf is returned.
    double apply_joint(const std::vector<EdgeOp>& ops, std::vector<EdgeOp>& undo,
                       const PriorOpts& opts) {
        undo.clear();
        double dS = 0.0;
        for (const EdgeOp& op : ops) {
            bool pres0 = has_edge(op.u, op.v);
            double w0 = pres0 ? get_x(op.u, op.v) : 0.0;
            double d = edge_move_dS(op.u, op.v, op.present, op.w, opts);
            if (!std::isfinite(d)) {
                std::reverse(undo.begin(), undo.end());
                undo_joint(undo, opts);
                undo.clear();
                return INF;
            }
            apply_edge_move(op.u, op.v, op.present, op.w, opts);
            undo.push_back({op.u, op.v, pres0, w0});
            dS += d;
        }
        std::reverse(undo.begin(), undo.end());
        return dS;
    }

    void undo_joint(const std::vector<EdgeOp>& undo, const PriorOpts& opts) {
        for (const EdgeOp& op : undo) apply_edge_move(op.u, op.v, op.present, op.w, opts);
    }

    // The distinct values in use (the keys of a histogram), kept as a vector
    // so that one can be drawn uniformly. sync() is called after each
    // accepted change. The hash map is only looked up, never iterated.
    struct ValSet {
        std::vector<long long> v;
        std::unordered_map<long long, size_t> pos;
        void init(const QuantHist& h) {
            v.clear();
            pos.clear();
            for (const auto& [k, c] : h.cnt) {
                pos[static_cast<long long>(k)] = v.size();
                v.push_back(static_cast<long long>(k));
            }
        }
        void sync(long long k, bool present) {
            auto it = pos.find(k);
            if (present) {
                if (it == pos.end()) {
                    pos[k] = v.size();
                    v.push_back(k);
                }
            } else if (it != pos.end()) {
                size_t p = it->second;
                long long last = v.back();
                v[p] = last;
                pos[last] = p;
                v.pop_back();
                pos.erase(k);
            }
        }
    };

    // Finite-temperature posterior MCMC sweep (beta = 1)
    //
    // The moves follow graph-tool's DynamicsBlockState.mcmc_sweep():
    // single node parameters and weights with "new" and "old" values
    // (theta_mcmc_sweep, edge_mcmc_sweep), the sweeps over the values in
    // use (tvals_sweep, xvals_sweep), adding and deleting edges
    // (edge_mcmc_sweep), exchanging the states of dyads
    // (swap_mcmc_sweep), and the partition. A new value of a weight or a
    // node parameter is a random-walk step on the grid, and an added edge
    // draws its weight uniformly from a window. With bisection = true a
    // new value is proposed twice per visit, by the random walk and by
    // graph-tool's bisection sampler (BisectionSampler), which approximates
    // the conditional distribution of the value, and an added edge draws
    // its weight from the bisection sampler. With bisection = false no
    // sampler is built and the sweep is the one without it, draw for draw.
    //
    // p_old is the probability that a single-value proposal takes a value
    // already in use (graph-tool's pold / (pold + pnew)); it only applies to
    // the values that have a histogram prior (xdist, tdist). With the
    // bisection sampler, the value in use is drawn uniformly with
    // probability p_xu (weights) or p_tu (node parameters), and is
    // otherwise the one nearest to a draw from the sampler (graph-tool's
    // pxu and ptu).
    size_t n_bisect() const { return _n_bisect; }

    void mcmc_sweep(Rng& rng, double beta, const std::vector<uint64_t>& cands,
                    const PriorOpts& opts, double w_step, double t_step,
                    bool update_sbm,
                    double& total_dS, size_t& nattempts, size_t& nmoves,
                    double p_old = 0.5, bool merge_split = true,
                    bool bisection = false, double p_xu = 0.1, double p_tu = 0.1) {
        // The description length charges a weight (and a node parameter) the
        // probability of a cell of width xdelta (tdelta), so the state that
        // is sampled lives on that grid: every proposal is a whole number of
        // grid steps, the reverse proposal has the same probability, and the
        // prior's cell probability is the mass of the state, with no Jacobian
        // in the acceptance. Drawing the weight from a continuous range
        // instead left each edge short of a factor xdelta (18 nats at the
        // default 1e-8).
        //
        // The random walk takes a uniform whole number of grid steps in
        // [-m, m], m >= 1.
        auto walk_reach = [](double step, double delta) -> long long {
            double m_d = std::floor(step / delta);
            return (m_d < 1.0) ? 1 : ((m_d > 4e18) ? 4000000000000000000LL
                                                    : static_cast<long long>(m_d));
        };
        auto walk_steps = [&](long long m) -> long long {
            long long span = 2 * m + 1;
            return static_cast<long long>(std::floor(rng.unif() * static_cast<double>(span))) - m;
        };
        // probability that the walk goes from cell k0 to cell k1 (the same
        // both ways)
        auto walk_prob = [](long long k0, long long k1, long long m) -> double {
            long long d = (k1 > k0) ? (k1 - k0) : (k0 - k1);
            return (d >= 1 && d <= m) ? 1.0 / (2.0 * static_cast<double>(m) + 1.0) : 0.0;
        };
        auto hist_count = [](const QuantHist& h, long long k) -> long long {
            auto it = h.cnt.find(static_cast<int64_t>(k));
            return it == h.cnt.end() ? 0LL : static_cast<long long>(it->second);
        };
        auto accept = [&](double log_a) {
            return log_a >= 0.0 || rng.unif() < std::exp(log_a);
        };
        if (!(p_old >= 0.0)) p_old = 0.0;
        if (p_old > 1.0) p_old = 1.0;
        p_xu = std::min(std::max(p_xu, 0.0), 1.0);
        p_tu = std::min(std::max(p_tu, 0.0), 1.0);

        // The bisection sampler (BisectionSampler) is built from the part
        // of the description length that depends on the one value, which
        // is the same function before and after that value moves (see
        // exclude_edge() for what makes it the same to the last bit). So
        // one sampler gives the probability of the proposed cell and, for
        // the reverse move, of the current one.
        //
        // The value in use nearest to a draw x (graph-tool's
        // SetBisectionSampler). The histogram is not empty.
        auto nearest_val = [](const QuantHist& h, double x) -> long long {
            double kx = x / h.delta;
            double kc = std::ceil(kx);
            int64_t kq = (kc < -4e18) ? std::numeric_limits<int64_t>::min()
                       : (kc > 4e18) ? std::numeric_limits<int64_t>::max()
                       : static_cast<int64_t>(kc);
            auto it = h.cnt.lower_bound(kq);
            if (it == h.cnt.end()) return static_cast<long long>(std::prev(it)->first);
            if (it == h.cnt.begin()) return static_cast<long long>(it->first);
            double kb = static_cast<double>(it->first);
            double ka = static_cast<double>(std::prev(it)->first);
            return static_cast<long long>((kx - ka) < (kb - kx) ? std::prev(it)->first : it->first);
        };
        // The probability that the value in use nearest to a draw is k:
        // the mass of the draws between the midpoints to its neighbours.
        // k must be in use. With has_add, the set of values in use also
        // holds k_add (the set as it is after a move that created k_add).
        auto nearest_prob = [](const BisectionSampler& bs, const QuantHist& h, long long k,
                               bool has_add, long long k_add) -> double {
            auto it = h.cnt.lower_bound(static_cast<int64_t>(k));
            bool hp = false, hn = false;
            long long kp = 0, kn = 0;
            if (it != h.cnt.begin()) {
                kp = static_cast<long long>(std::prev(it)->first);
                hp = true;
            }
            if (it != h.cnt.end() && it->first == k) ++it;
            if (it != h.cnt.end()) {
                kn = static_cast<long long>(it->first);
                hn = true;
            }
            if (has_add && k_add < k && (!hp || k_add > kp)) { kp = k_add; hp = true; }
            if (has_add && k_add > k && (!hn || k_add < kn)) { kn = k_add; hn = true; }
            double a = hp ? 0.5 * (static_cast<double>(kp) + static_cast<double>(k)) * h.delta : -INF;
            double b = hn ? 0.5 * (static_cast<double>(k) + static_cast<double>(kn)) * h.delta : INF;
            return bs.seg().mass(a, b);
        };
        BisectionSampler bsamp;
        // without the bisection sampler only the random walk proposes
        const int n_kernels = bisection ? 2 : 1;
        BisectArgs ba_x;
        ba_x.min_bound = _xmin;
        ba_x.max_bound = _xmax;
        ExcludedEdge excl;
        auto build_edge_sampler = [&](int u, int v) {
            exclude_edge(u, v, excl);
            ++_n_bisect;
            bsamp.build([&](double w) { return edge_cond_S(u, v, w, opts); },
                        ba_x, beta, opts.xdelta);
            restore_edge(excl);
        };

        // 1. Node parameters (graph-tool's theta_mcmc_sweep). Under the
        //    histogram prior (tdist) two nodes are cheaper when they hold
        //    the same value, but a random walk only lands on a value in use
        //    by coincidence (one cell in 2 * t_step / tdelta). So with
        //    probability p_old the proposal is one of the K values in use,
        //    drawn uniformly (graph-tool's uniform choice, ptu), and
        //    otherwise a random-walk step. The acceptance uses the
        //    probability of the proposed value under the mixture of the
        //    two, forwards and backwards, each in its own state: the
        //    number of values in use changes when the node leaves a value
        //    that no other node holds or reaches one that none holds, and
        //    going back to a value no other node holds is only possible by
        //    the walk.
        std::vector<ValSet> tvals(_q_t);
        for (int l = 0; l < _q_t; ++l) {
            bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
            if (!td || !(p_old > 0.0) || !(t_step > 0.0)) continue;
            double tdel = (l < static_cast<int>(opts.tdelta.size())) ? opts.tdelta[l] : 1e-8;
            ensure_t_hist(l, tdel);
            tvals[l].init(_t_hist[l]);
        }
        for (int i = 0; i < _N; ++i) {
            for (int l = 0; l < _q_t; ++l) {
                if (!(t_step > 0.0)) continue;
                double tdel = (l < static_cast<int>(opts.tdelta.size())) ? opts.tdelta[l] : 1e-8;
                bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
                const double po = td ? p_old : 0.0;
                ValSet& vs = tvals[l];
                // which = 0: the random walk; which = 1: the bisection
                // sampler. Each is a Metropolis-Hastings move of its own.
                for (int which = 0; which < n_kernels; ++which) {
                    ++nattempts;
                    long long m = walk_reach(t_step, tdel);
                    double t0 = _theta[i][l];
                    long long k0 = std::llround(t0 / tdel);
                    long long k1;
                    if (which == 1) {
                        BisectArgs ba;
                        ba.min_bound = _tmin[l];
                        ba.max_bound = _tmax[l];
                        ++_n_bisect;
                        bsamp.build([&](double t) { return theta_cond_S(i, l, t, opts); },
                                    ba, beta, tdel);
                    }
                    if (po > 0.0 && rng.unif() < po) {
                        if (which == 0 || rng.unif() < p_tu) {
                            k1 = vs.v[rng.index(vs.v.size())];
                        } else {
                            k1 = nearest_val(_t_hist[l], bsamp.draw(rng));
                        }
                    } else {
                        k1 = (which == 0) ? k0 + walk_steps(m) : bsamp.sample_cell(rng);
                    }
                    if (k1 == k0) continue;
                    double t1 = tdel * static_cast<double>(k1);
                    if (t1 < _tmin[l] || t1 > _tmax[l]) continue;
                    double log_q = 0.0;
                    long long c0 = 0, c1 = 0;
                    if (po > 0.0) {
                        ensure_t_hist(l, tdel);
                        c0 = hist_count(_t_hist[l], k0);
                        c1 = hist_count(_t_hist[l], k1);
                    }
                    if (po > 0.0 || which == 1) {
                        double K0 = static_cast<double>(vs.v.size());
                        double K1 = K0 - (c0 == 1 ? 1.0 : 0.0) + (c1 == 0 ? 1.0 : 0.0);
                        double q_fwd, q_rev;
                        if (which == 0) {
                            double pw = (1.0 - po) * walk_prob(k0, k1, m);
                            q_fwd = (c1 > 0 ? po / K0 : 0.0) + pw;
                            q_rev = (c0 > 1 ? po / K1 : 0.0) + pw;
                        } else {
                            // forwards in the set of values in use now;
                            // backwards in the set after the move, which
                            // holds k1 and, as the old-value proposal can
                            // only return to a value another node holds,
                            // still holds k0
                            q_fwd = (1.0 - po) * bsamp.cell_prob(k1);
                            q_rev = (1.0 - po) * bsamp.cell_prob(k0);
                            if (c1 > 0) {
                                q_fwd += po * (p_tu / K0 + (1.0 - p_tu) *
                                               nearest_prob(bsamp, _t_hist[l], k1, false, 0));
                            }
                            if (c0 > 1) {
                                q_rev += po * (p_tu / K1 + (1.0 - p_tu) *
                                               nearest_prob(bsamp, _t_hist[l], k0, c1 == 0, k1));
                            }
                        }
                        if (!(q_rev > 0.0) || !(q_fwd > 0.0)) continue;
                        log_q = std::log(q_rev) - std::log(q_fwd);
                    }
                    double dS = theta_move_dS(i, l, t1, opts);
                    if (!std::isfinite(dS)) continue;
                    if (accept(-beta * dS + log_q)) {
                        apply_theta_move(i, l, t1);
                        if (po > 0.0) {
                            vs.sync(k0, c0 > 1);
                            vs.sync(k1, true);
                        }
                        total_dS += dS;
                        ++nmoves;
                    }
                }
            }
        }

        // 1b. Node parameter values (graph-tool's tvals_sweep). Once nodes
        //     share a value, moving them one at a time has to pay for a new
        //     value first. Move all the nodes holding one value together by
        //     a random-walk step, each value in turn. As in graph-tool, a
        //     step onto a value held by other nodes is skipped, so the
        //     grouping of the nodes by value does not change during this
        //     pass and the proposal is symmetric.
        for (int l = 0; l < _q_t; ++l) {
            bool td = (l < static_cast<int>(opts.tdist.size())) ? opts.tdist[l] : false;
            if (!td || !(t_step > 0.0)) continue;
            double tdel = (l < static_cast<int>(opts.tdelta.size())) ? opts.tdelta[l] : 1e-8;
            ensure_t_hist(l, tdel);
            long long m = walk_reach(t_step, tdel);
            std::map<long long, std::vector<int>> groups;
            for (int i = 0; i < _N; ++i) groups[std::llround(_theta[i][l] / tdel)].push_back(i);
            std::vector<long long> vals;
            for (const auto& [k, g] : groups) vals.push_back(k);
            rng.shuffle(vals);
            std::vector<double> t_old;
            for (long long k0 : vals) {
                ++nattempts;
                long long st = walk_steps(m);
                if (st == 0) continue;
                long long k1 = k0 + st;
                if (hist_count(_t_hist[l], k1) > 0) continue;
                double t1 = tdel * static_cast<double>(k1);
                if (t1 < _tmin[l] || t1 > _tmax[l]) continue;
                const std::vector<int>& g = groups[k0];
                t_old.clear();
                double dS = 0.0;
                for (int i : g) {
                    double d = theta_move_dS(i, l, t1, opts);
                    if (!std::isfinite(d)) { dS = INF; break; }
                    t_old.push_back(_theta[i][l]);
                    apply_theta_move(i, l, t1);
                    dS += d;
                }
                if (std::isfinite(dS) && accept(-beta * dS)) {
                    total_dS += dS;
                    ++nmoves;
                    std::vector<int> moved = g;
                    groups.erase(k0);
                    groups[k1] = std::move(moved);
                } else {
                    for (size_t a = t_old.size(); a-- > 0;) apply_theta_move(g[a], l, t_old[a]);
                }
            }
        }

        // 2. Weights of the active edges (the x_old and x_new moves of
        //    graph-tool's edge_mcmc_sweep): as for the node parameters,
        //    with probability p_old (under xdist) the proposal is one of
        //    the values in use, drawn uniformly, and otherwise a
        //    random-walk step.
        const double xdel = opts.xdelta;
        const double po_x = opts.xdist ? p_old : 0.0;
        const long long m_x = walk_reach(w_step, xdel);
        ValSet xvals;
        if (po_x > 0.0) {
            ensure_x_hist(xdel);
            xvals.init(_x_hist);
        }
        std::vector<uint64_t> act = _active;
        rng.shuffle(act);
        for (uint64_t k : act) {
            if (!(w_step > 0.0)) break;
            auto [u, v] = unpack_key(k);
            // which = 0: the random walk; which = 1: the bisection sampler
            for (int which = 0; which < n_kernels; ++which) {
                ++nattempts;
                double w0 = get_x(u, v);
                long long k0 = std::llround(w0 / xdel);
                long long k1;
                if (which == 1) build_edge_sampler(u, v);
                if (po_x > 0.0 && rng.unif() < po_x) {
                    if (which == 0 || rng.unif() < p_xu) {
                        k1 = xvals.v[rng.index(xvals.v.size())];
                    } else {
                        k1 = nearest_val(_x_hist, bsamp.draw(rng));
                    }
                } else {
                    k1 = (which == 0) ? k0 + walk_steps(m_x) : bsamp.sample_cell(rng);
                }
                if (k1 == k0 || k1 == 0) continue;
                double w1 = xdel * static_cast<double>(k1);
                if (w1 < _xmin || w1 > _xmax) continue;
                double log_q = 0.0;
                long long c0 = 0, c1 = 0;
                if (po_x > 0.0) {
                    ensure_x_hist(xdel);
                    c0 = hist_count(_x_hist, k0);
                    c1 = hist_count(_x_hist, k1);
                }
                if (po_x > 0.0 || which == 1) {
                    double K0 = static_cast<double>(xvals.v.size());
                    double K1 = K0 - (c0 == 1 ? 1.0 : 0.0) + (c1 == 0 ? 1.0 : 0.0);
                    double q_fwd, q_rev;
                    if (which == 0) {
                        double pw = (1.0 - po_x) * walk_prob(k0, k1, m_x);
                        q_fwd = (c1 > 0 ? po_x / K0 : 0.0) + pw;
                        q_rev = (c0 > 1 ? po_x / K1 : 0.0) + pw;
                    } else {
                        q_fwd = (1.0 - po_x) * bsamp.cell_prob(k1);
                        q_rev = (1.0 - po_x) * bsamp.cell_prob(k0);
                        if (c1 > 0) {
                            q_fwd += po_x * (p_xu / K0 + (1.0 - p_xu) *
                                             nearest_prob(bsamp, _x_hist, k1, false, 0));
                        }
                        if (c0 > 1) {
                            q_rev += po_x * (p_xu / K1 + (1.0 - p_xu) *
                                             nearest_prob(bsamp, _x_hist, k0, c1 == 0, k1));
                        }
                    }
                    if (!(q_rev > 0.0) || !(q_fwd > 0.0)) continue;
                    log_q = std::log(q_rev) - std::log(q_fwd);
                }
                double dS = edge_move_dS(u, v, true, w1, opts);
                if (!std::isfinite(dS)) continue;
                if (accept(-beta * dS + log_q)) {
                    apply_edge_move(u, v, true, w1, opts);
                    if (po_x > 0.0) {
                        xvals.sync(k0, c0 > 1);
                        xvals.sync(k1, true);
                    }
                    total_dS += dS;
                    ++nmoves;
                }
            }
        }

        // 2b. Weight values (graph-tool's xvals_sweep): move all the edges
        //     holding one weight value together by a random-walk step, with
        //     the same rules as for the node parameter values. The edges of
        //     a value may share endpoints, so the change is summed over the
        //     edges moved one after the other, and undone on rejection.
        std::vector<EdgeOp> ops, undo;
        if (opts.xdist && w_step > 0.0 && !_active.empty()) {
            ensure_x_hist(xdel);
            std::map<long long, std::vector<uint64_t>> groups;
            for (const auto& [k, w] : _x) groups[std::llround(w / xdel)].push_back(k);
            std::vector<long long> vals;
            for (auto& [k, g] : groups) {
                // the hash map's order is not reproducible
                std::sort(g.begin(), g.end());
                vals.push_back(k);
            }
            rng.shuffle(vals);
            for (long long k0 : vals) {
                ++nattempts;
                long long st = walk_steps(m_x);
                if (st == 0) continue;
                long long k1 = k0 + st;
                if (k1 == 0 || hist_count(_x_hist, k1) > 0) continue;
                double w1 = xdel * static_cast<double>(k1);
                if (w1 < _xmin || w1 > _xmax) continue;
                ops.clear();
                for (uint64_t ke : groups[k0]) {
                    auto [u, v] = unpack_key(ke);
                    ops.push_back({u, v, true, w1});
                }
                double dS = apply_joint(ops, undo, opts);
                if (!std::isfinite(dS)) continue;
                if (accept(-beta * dS)) {
                    total_dS += dS;
                    ++nmoves;
                    std::vector<uint64_t> moved = std::move(groups[k0]);
                    groups.erase(k0);
                    groups[k1] = std::move(moved);
                    if (po_x > 0.0) {
                        xvals.sync(k0, false);
                        xvals.sync(k1, true);
                    }
                } else {
                    undo_joint(undo, opts);
                }
            }
        }

        // 3. Reversible add/delete edge moves over candidate dyads (a fixed
        //    list). Without the bisection sampler an added edge gets, with probability p_old (under
        //    xdist, and if any value is in use), one of the K values in
        //    use, drawn uniformly, and otherwise a weight drawn uniformly
        //    from the n_c grid cells k_lo, ..., k_hi of the window (a draw
        //    of 0 is a rejected attempt). The reverse is the deletion,
        //    proposed with probability 1, so the acceptance carries the
        //    probability q_add of the weight under the mixture, in the
        //    state without the edge. A weight that the add could not have
        //    proposed is not deleted.
        //    With the bisection sampler the weight of an added edge comes
        //    from the sampler of the dyad, as in graph-tool: with probability p_old
        //    (under xdist, and if any value is in use) a value in use, drawn
        //    uniformly with probability p_xu and otherwise the one nearest
        //    to a draw from the sampler, and with probability 1 - p_old the
        //    grid cell of a draw. A draw of 0 is a rejected attempt. The
        //    reverse is the deletion, proposed with probability 1, so the
        //    acceptance carries the probability q_add of the weight, in the
        //    state without the edge. The sampler of the dyad is the same
        //    with and without the edge.
        // the probability that the add proposes cell kw, in a state (without
        // the edge) where K values are in use and kw is one of them or not
        if (!bisection) {
            double lo_p = (_model == DYN_EPIDEMICS) ? std::max(_xmin, -5.0) : std::max(_xmin, -3.0);
            double hi_p = (_model == DYN_EPIDEMICS) ? std::min(_xmax, -1e-4) : std::min(_xmax, 3.0);
            long long k_lo = static_cast<long long>(std::ceil(lo_p / xdel));
            long long k_hi = static_cast<long long>(std::floor(hi_p / xdel));
            // no cell in the window: no edge can be added, and none is deleted
            const bool can_add = (hi_p > lo_p) && (k_hi >= k_lo) && !(k_lo == 0 && k_hi == 0);
            double n_c = static_cast<double>(k_hi - k_lo) + 1.0;
            // the probability that the add proposes cell kw, in a state (without
            // the edge) where K values are in use and kw is one of them or not
            auto q_add = [&](long long kw, bool in_use, double K) -> double {
                double pe = (K > 0.0) ? po_x : 0.0;
                double q = (kw >= k_lo && kw <= k_hi) ? (1.0 - pe) / n_c : 0.0;
                if (pe > 0.0 && in_use) q += pe / K;
                return q;
            };

            std::vector<uint64_t> ord = cands;
            rng.shuffle(ord);
            for (uint64_t k : ord) {
                if (!can_add) break;
                auto [u, v] = unpack_key(k);
                ++nattempts;
                bool cur_pres = has_edge(u, v);
                if (po_x > 0.0) ensure_x_hist(xdel);
                double K0 = static_cast<double>(xvals.v.size());
                if (!cur_pres) {
                    long long kw;
                    if (po_x > 0.0 && K0 > 0.0 && rng.unif() < po_x) {
                        kw = xvals.v[rng.index(xvals.v.size())];
                    } else {
                        kw = k_lo + static_cast<long long>(std::floor(rng.unif() * n_c));
                        if (kw > k_hi) kw = k_hi;
                    }
                    if (kw == 0) continue;
                    double w1 = xdel * static_cast<double>(kw);
                    double q = q_add(kw, po_x > 0.0 && hist_count(_x_hist, kw) > 0, K0);
                    if (!(q > 0.0)) continue;
                    double dS = edge_move_dS(u, v, true, w1, opts);
                    if (!std::isfinite(dS)) continue;
                    // P_fwd(0 -> w1) = q; P_rev(w1 -> 0) = 1
                    if (accept(-beta * dS - std::log(q))) {
                        apply_edge_move(u, v, true, w1, opts);
                        if (po_x > 0.0) xvals.sync(kw, true);
                        total_dS += dS;
                        ++nmoves;
                    }
                } else {
                    double w0 = get_x(u, v);
                    long long k0 = std::llround(w0 / xdel);
                    long long c0 = (po_x > 0.0) ? hist_count(_x_hist, k0) : 0;
                    double q = q_add(k0, c0 > 1, K0 - (c0 == 1 ? 1.0 : 0.0));
                    if (!(q > 0.0)) continue;  // the add could not have made it
                    double dS = edge_move_dS(u, v, false, 0.0, opts);
                    if (!std::isfinite(dS)) continue;
                    // P_fwd(w0 -> 0) = 1; P_rev(0 -> w0) = q
                    if (accept(-beta * dS + std::log(q))) {
                        apply_edge_move(u, v, false, 0.0, opts);
                        if (po_x > 0.0) xvals.sync(k0, c0 > 1);
                        total_dS += dS;
                        ++nmoves;
                    }
                }
            }
        } else {
            auto q_add = [&](long long kw, bool in_use, double K) -> double {
                double pe = (K > 0.0) ? po_x : 0.0;
                double q = (1.0 - pe) * bsamp.cell_prob(kw);
                if (pe > 0.0 && in_use) {
                    q += pe * (p_xu / K + (1.0 - p_xu) * nearest_prob(bsamp, _x_hist, kw, false, 0));
                }
                return q;
            };

            std::vector<uint64_t> ord = cands;
            rng.shuffle(ord);
            for (uint64_t k : ord) {
                auto [u, v] = unpack_key(k);
                if (!valid_dyad(u, v)) continue;
                ++nattempts;
                bool cur_pres = has_edge(u, v);
                if (po_x > 0.0) ensure_x_hist(xdel);
                double K0 = static_cast<double>(xvals.v.size());
                build_edge_sampler(u, v);
                if (!cur_pres) {
                    long long kw;
                    if (po_x > 0.0 && K0 > 0.0 && rng.unif() < po_x) {
                        if (rng.unif() < p_xu) {
                            kw = xvals.v[rng.index(xvals.v.size())];
                        } else {
                            kw = nearest_val(_x_hist, bsamp.draw(rng));
                        }
                    } else {
                        kw = bsamp.sample_cell(rng);
                    }
                    if (kw == 0) continue;
                    double w1 = xdel * static_cast<double>(kw);
                    double q = q_add(kw, po_x > 0.0 && hist_count(_x_hist, kw) > 0, K0);
                    if (!(q > 0.0)) continue;
                    double dS = edge_move_dS(u, v, true, w1, opts);
                    if (!std::isfinite(dS)) continue;
                    // P_fwd(0 -> w1) = q; P_rev(w1 -> 0) = 1
                    if (accept(-beta * dS - std::log(q))) {
                        apply_edge_move(u, v, true, w1, opts);
                        if (po_x > 0.0) xvals.sync(kw, true);
                        total_dS += dS;
                        ++nmoves;
                    }
                } else {
                    double w0 = get_x(u, v);
                    long long k0 = std::llround(w0 / xdel);
                    long long c0 = (po_x > 0.0) ? hist_count(_x_hist, k0) : 0;
                    // without the edge, k0 is still in use if another edge
                    // holds it, and then the values in use are the same
                    double q = q_add(k0, c0 > 1, K0 - (c0 == 1 ? 1.0 : 0.0));
                    if (!(q > 0.0)) continue;  // the add could not have made it
                    double dS = edge_move_dS(u, v, false, 0.0, opts);
                    if (!std::isfinite(dS)) continue;
                    // P_fwd(w0 -> 0) = 1; P_rev(0 -> w0) = q
                    if (accept(-beta * dS + std::log(q))) {
                        apply_edge_move(u, v, false, 0.0, opts);
                        if (po_x > 0.0) xvals.sync(k0, c0 > 1);
                        total_dS += dS;
                        ++nmoves;
                    }
                }
            }
        }

        // 3b. Exchanges of dyad states (graph-tool's swap_mcmc_sweep).
        //     Moving an edge by deleting it and adding it elsewhere has to
        //     pass through a state without it, which a well supported edge
        //     seldom does. These moves keep every weight and only change
        //     where it sits, so the weight histogram does not change.
        //     "Replace" takes an edge (u, v) and another dyad (s, v) and
        //     exchanges their states: the edge moves to (s, v) if that is
        //     empty, and the two edges exchange weights otherwise. "Swap"
        //     takes two edges (u, v) and (s, t) and exchanges the states of
        //     (u, v) and (s, v) and those of (s, t) and (u, t).
        //
        //     graph-tool draws v, then u among its neighbours and s from
        //     its general dyad proposal, and sums the proposal probability
        //     over the labelings. Here the edge is drawn uniformly from
        //     the edges and s uniformly from the candidate partners of v,
        //     a list that does not depend on the state, and every dyad of
        //     the move must be a candidate. An exchange is then proposed
        //     in as many ways after it as before (the same dyads hold the
        //     same states, in other places), so the proposal is symmetric.
        //     In a directed graph v is the target, whose data term is the
        //     one that changes; undirected, either end. Self-loops are
        //     left alone.
        if (!_active.empty() && !cands.empty()) {
            // candidate partners: nb_out[u] holds the v of the candidates
            // (u, v) and nb_in[v] the u; one list serves both when undirected
            std::vector<std::vector<int>> nb_out(_N), nb_in(_directed ? _N : 0);
            for (uint64_t kc : cands) {
                auto [a, b] = unpack_key(kc);
                if (a == b) continue;
                nb_out[a].push_back(b);
                if (_directed) nb_in[b].push_back(a);
                else nb_out[b].push_back(a);
            }
            auto dedup = [](std::vector<std::vector<int>>& nb) {
                for (auto& x : nb) {
                    std::sort(x.begin(), x.end());
                    x.erase(std::unique(x.begin(), x.end()), x.end());
                }
            };
            dedup(nb_out);
            dedup(nb_in);
            // is (a -> b), or {a, b}, a candidate dyad?
            auto is_cand = [&](int a, int b) {
                return std::binary_search(nb_out[a].begin(), nb_out[a].end(), b);
            };
            // exchange the states of the dyads (a, b) and (c, d)
            auto exchange = [&](int a, int b, int c, int d) {
                bool p1 = has_edge(a, b), p2 = has_edge(c, d);
                double x1 = p1 ? get_x(a, b) : 0.0, x2 = p2 ? get_x(c, d) : 0.0;
                if (p1 == p2 && (!p1 || x1 == x2)) return;
                ops.push_back({a, b, p2, x2});
                ops.push_back({c, d, p1, x1});
            };
            const size_t n_att = _active.size();  // the number of edges does not change
            for (size_t att = 0; att < n_att; ++att) {
                ++nattempts;
                bool do_swap = rng.unif() < 0.5;
                auto [a1, b1] = unpack_key(_active[rng.index(_active.size())]);
                if (a1 == b1) continue;
                ops.clear();
                if (!do_swap) {
                    // the end that stays: the target, or either end
                    if (!_directed && rng.unif() < 0.5) std::swap(a1, b1);
                    if (!is_cand(a1, b1)) continue;
                    const auto& nb = _directed ? nb_in[b1] : nb_out[b1];
                    int s = nb[rng.index(nb.size())];
                    if (s == a1 || s == b1) continue;
                    exchange(a1, b1, s, b1);
                } else {
                    // a second edge: the pair is ordered
                    auto [a2, b2] = unpack_key(_active[rng.index(_active.size())]);
                    if (!_directed) {
                        // an undirected edge has no first end: draw one
                        if (rng.unif() < 0.5) std::swap(a1, b1);
                        if (rng.unif() < 0.5) std::swap(a2, b2);
                    }
                    // four different vertices, which also rules out the same edge
                    if (a2 == b2 || a1 == a2 || a1 == b2 || b1 == a2 || b1 == b2) continue;
                    if (!is_cand(a1, b1) || !is_cand(a2, b2) ||
                        !is_cand(a1, b2) || !is_cand(a2, b1)) continue;
                    exchange(a1, b1, a2, b1);
                    exchange(a2, b2, a1, b2);
                }
                if (ops.empty()) continue;
                double dS = apply_joint(ops, undo, opts);
                if (!std::isfinite(dS)) continue;
                if (accept(-beta * dS)) {
                    total_dS += dS;
                    ++nmoves;
                } else {
                    undo_joint(undo, opts);
                }
            }
        }

        // 4. SBM partition sweep
        if (opts.sbm && update_sbm && _N > 1) {
            _prior.mcmc_sweep(rng, beta, 1.0, 0.01, total_dS, nattempts, nmoves);
            // Merges and splits of groups, as in the other reconstruction
            // samplers: single-vertex moves almost never change the number
            // of groups of a partition that starts with too few.
            if (merge_split) {
                _prior.merge_split_mcmc(rng, beta, 1.0, 3, 10, total_dS, nattempts, nmoves);
            }
        }
    }


private:
    int _model, _N;
    bool _directed, _self_loops;
    int _q_t;
    bool _has_zero, _exposed, _positive;
    double _pslack;
    double _xmin, _xmax;
    std::vector<double> _tmin, _tmax;
    int64_t _M_dyads = 0;
    int _M = 0;

    DynBlockPrior _prior;
    gt_hash_map<uint64_t, double> _x;
    std::vector<gt_hash_map<int, double>> _adj_in, _adj_out;
    std::vector<double> _abs_deg;
    std::vector<std::vector<double>> _theta;
    std::vector<double> _node_nll;
    double _total_nll = 0.0;
    double _nll_weight = 1.0;

    // Flattened data [i * _M + m]
    std::vector<double> _s_prev, _s_next;
    std::vector<int> _si_prev, _si_next;
    int _f_q = 0;
    std::vector<double> _f;

    // Gram-matrix sufficient statistics for DYN_PSEUDO_NORMAL
    size_t _n_bisect = 0;  // bisection samplers built by mcmc_sweep()
    bool _use_gram = false;
    double _M_eff = 0.0;
    std::vector<double> _G, _s_sum;
    std::vector<double> _pn_C, _pn_D, _pn_H;

    // Cached local fields:
    // - Ising / CIsing / Epidemics / Normal / Linear: _h[i * _M + m] = sum_j W_{ij} s_prev[j, m]
    //   (for Epidemics: sum_{j->i, s_prev[j,m]==1} x_{ji})
    // - Potts: _h_potts[(i * _f_q + r) * _M + m] = sum_j W_{ij} f[r, s_prev[j, m]]
    std::vector<double> _h, _h_potts;

    std::vector<uint64_t> _active;
    gt_hash_map<uint64_t, size_t> _active_pos;
    mutable QuantHist _x_hist;
    mutable std::vector<QuantHist> _t_hist;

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

    void recompute_vertex_field(int i) {
        if (_use_gram) {
            double c = 0.0, d = 0.0, h = 0.0;
            const double* gi = &_G[static_cast<size_t>(i) * _N];
            for (const auto& [k, wk] : _adj_in[i]) {
                c += wk * gi[k];
                d += wk * _s_sum[k];
                const double* gk = &_G[static_cast<size_t>(k) * _N];
                for (const auto& [k2, wk2] : _adj_in[i]) {
                    h += wk * wk2 * gk[k2];
                }
            }
            _pn_C[i] = c;
            _pn_D[i] = d;
            _pn_H[i] = std::max(0.0, h);
            return;
        }
        if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            double* hi = &_h_potts[static_cast<size_t>(i) * _f_q * _M];
            std::fill(hi, hi + static_cast<size_t>(_f_q) * _M, 0.0);
            for (const auto& [j, w] : _adj_in[i]) {
                const int* sj = &_si_prev[static_cast<size_t>(j) * _M];
                for (int r = 0; r < _f_q; ++r) {
                    double* hir = hi + static_cast<size_t>(r) * _M;
                    const double* fr = &_f[r * _f_q];
                    for (int m = 0; m < _M; ++m) hir[m] += w * fr[sj[m]];
                }
            }
            return;
        }
        double* hi = &_h[static_cast<size_t>(i) * _M];
        std::fill(hi, hi + _M, 0.0);
        if (_model == DYN_EPIDEMICS) {
            for (const auto& [j, w] : _adj_in[i]) {
                const double* sj = &_s_prev[static_cast<size_t>(j) * _M];
                for (int m = 0; m < _M; ++m) {
                    if (sj[m] == 1.0) hi[m] += w;
                }
            }
        } else {
            for (const auto& [j, w] : _adj_in[i]) {
                const double* sj = &_s_prev[static_cast<size_t>(j) * _M];
                for (int m = 0; m < _M; ++m) hi[m] += w * sj[m];
            }
        }
    }

    void apply_vertex_field_delta(int i, int j, double dw) {
        if (_use_gram) {
            // Note: apply_edge_move() already updated _adj_in[i][j] to w_new
            double pij_new = 0.0;
            const double* gj = &_G[static_cast<size_t>(j) * _N];
            for (const auto& [k, wk] : _adj_in[i]) {
                pij_new += wk * gj[k];
            }
            _pn_C[i] += dw * _G[static_cast<size_t>(i) * _N + j];
            _pn_D[i] += dw * _s_sum[j];
            _pn_H[i] = std::max(0.0, _pn_H[i] + 2.0 * dw * pij_new - dw * dw * gj[j]);
            return;
        }
        if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            double* hi = &_h_potts[static_cast<size_t>(i) * _f_q * _M];
            const int* sj = &_si_prev[static_cast<size_t>(j) * _M];
            for (int r = 0; r < _f_q; ++r) {
                double* hir = hi + static_cast<size_t>(r) * _M;
                const double* fr = &_f[r * _f_q];
                for (int m = 0; m < _M; ++m) hir[m] += dw * fr[sj[m]];
            }
            return;
        }
        double* hi = &_h[static_cast<size_t>(i) * _M];
        const double* sj = &_s_prev[static_cast<size_t>(j) * _M];
        if (_model == DYN_EPIDEMICS) {
            for (int m = 0; m < _M; ++m) {
                if (sj[m] == 1.0) hi[m] += dw;
            }
        } else {
            for (int m = 0; m < _M; ++m) hi[m] += dw * sj[m];
        }
    }

    double eval_vertex_nll_with_edge_delta(int i, int j, double dw, double d_abs) const {
        return _nll_weight * eval_vertex_nll_raw(i, j, dw, d_abs);
    }

    double eval_vertex_nll_raw(int i, int j, double dw, double d_abs) const {
        if (_model == DYN_PSEUDO_NORMAL && _use_gram) {
            double th0 = _theta[i][0];
            double mu = _theta[i][1];
            if (_positive) {
                double k_abs = _abs_deg[i] + d_abs;
                if (k_abs > 0.0) th0 = std::min(-0.5 * std::log(k_abs) - _pslack, th0);
            }
            double s2 = std::exp(2.0 * th0);
            double inv_s2 = std::exp(-2.0 * th0);
            double pij = 0.0;
            if (dw != 0.0) {
                const double* gj = &_G[static_cast<size_t>(j) * _N];
                for (const auto& [k, wk] : _adj_in[i]) {
                    pij += wk * gj[k];
                }
            }
            double ci = _pn_C[i] + dw * _G[static_cast<size_t>(i) * _N + j];
            double di = _pn_D[i] + dw * _s_sum[j];
            double hi_val = _pn_H[i] + 2.0 * dw * pij +
                            dw * dw * _G[static_cast<size_t>(j) * _N + j];
            double quad_s = _G[static_cast<size_t>(i) * _N + i] -
                            2.0 * mu * _s_sum[i] + _M_eff * mu * mu;
            return 0.5 * (quad_s * inv_s2 + 2.0 * (ci - mu * di) + s2 * hi_val) +
                   _M_eff * (th0 + HALF_LOG_2PI);
        }

        if (_model == DYN_PSEUDO_POTTS || _model == DYN_POTTS_GLAUBER) {
            const double* hi = &_h_potts[static_cast<size_t>(i) * _f_q * _M];
            const int* sj = &_si_prev[static_cast<size_t>(j) * _M];
            const int* si = &_si_next[static_cast<size_t>(i) * _M];
            const auto& thi = _theta[i];
            double nll = 0.0;
            std::vector<double> lg(_f_q);
            for (int m = 0; m < _M; ++m) {
                double mx = -INF;
                int sjm = sj[m];
                for (int r = 0; r < _f_q; ++r) {
                    double v = hi[static_cast<size_t>(r) * _M + m] + dw * _f[r * _f_q + sjm] + thi[r];
                    lg[r] = v;
                    if (v > mx) mx = v;
                }
                double sm = 0.0;
                for (int r = 0; r < _f_q; ++r) sm += std::exp(lg[r] - mx);
                nll += -(lg[si[m]] - (mx + std::log(sm)));
            }
            return nll;
        }

        const double* hi = &_h[static_cast<size_t>(i) * _M];
        const double* sj = &_s_prev[static_cast<size_t>(j) * _M];
        const double* sp = &_s_prev[static_cast<size_t>(i) * _M];
        const double* sn = &_s_next[static_cast<size_t>(i) * _M];

        if (_model == DYN_PSEUDO_ISING || _model == DYN_ISING_GLAUBER) {
            double th = _theta[i][0];
            double nll = 0.0;
            if (_has_zero) {
                for (int m = 0; m < _M; ++m) {
                    double fld = hi[m] + dw * sj[m] + th;
                    nll += -sn[m] * fld + log_1p2cosh(fld);
                }
            } else {
                for (int m = 0; m < _M; ++m) {
                    double fld = hi[m] + dw * sj[m] + th;
                    nll += -sn[m] * fld + log_2cosh(fld);
                }
            }
            return nll;
        }

        if (_model == DYN_PSEUDO_CISING || _model == DYN_CISING_GLAUBER) {
            double th = _theta[i][0];
            double nll = 0.0;
            for (int m = 0; m < _M; ++m) {
                double fld = hi[m] + dw * sj[m] + th;
                nll += -sn[m] * fld + log_2sinh_over_x(fld);
            }
            return nll;
        }

        if (_model == DYN_EPIDEMICS) {
            double th = _theta[i][0];
            double log_1m_r = log1mexp_d(th);  // log(1 - exp(theta_i))
            double target_inf = _exposed ? -1.0 : 1.0;
            double nll = 0.0;
            for (int m = 0; m < _M; ++m) {
                if (sp[m] == 0.0) {
                    double xsum = hi[m] + ((sj[m] == 1.0) ? dw : 0.0);
                    double log_stay = log_1m_r + xsum;  // <= 0
                    if (sn[m] == 0.0) {
                        nll -= log_stay;
                    } else if (sn[m] == target_inf) {
                        nll -= log1mexp_d(log_stay);
                    }
                }
            }
            return nll;
        }

        if (_model == DYN_PSEUDO_NORMAL || _model == DYN_NORMAL_GLAUBER) {
            double th0 = _theta[i][0];
            double mu = (_model == DYN_PSEUDO_NORMAL) ? _theta[i][1] : 0.0;
            if (_model == DYN_PSEUDO_NORMAL && _positive) {
                double k_abs = _abs_deg[i] + d_abs;
                if (k_abs > 0.0) th0 = std::min(-0.5 * std::log(k_abs) - _pslack, th0);
            }
            double s2 = std::exp(2.0 * th0);
            double inv_s2 = std::exp(-2.0 * th0);
            double c = th0 + HALF_LOG_2PI;
            double nll = 0.0;
            for (int m = 0; m < _M; ++m) {
                double ws = hi[m] + dw * sj[m];
                double mc = mu - s2 * ws;
                double diff = sn[m] - mc;
                nll += 0.5 * diff * diff * inv_s2 + c;
            }
            return nll;
        }

        if (_model == DYN_LINEAR_NORMAL) {
            double th0 = _theta[i][0];
            double inv_s2 = std::exp(-2.0 * th0);
            double c = th0 + HALF_LOG_2PI;
            double nll = 0.0;
            for (int m = 0; m < _M; ++m) {
                double ws = hi[m] + dw * sj[m];
                double diff = sn[m] - sp[m] - ws;
                nll += 0.5 * diff * diff * inv_s2 + c;
            }
            return nll;
        }
        return 0.0;
    }

    double compute_vertex_nll(int i) const {
        return eval_vertex_nll_with_edge_delta(i, 0, 0.0, 0.0);
    }
};

PriorOpts parse_prior_opts(Rcpp::List opts_list, int q_t) {
    PriorOpts p;
    if (opts_list.containsElementNamed("sbm")) p.sbm = Rcpp::as<bool>(opts_list["sbm"]);
    if (opts_list.containsElementNamed("latent_edges")) p.latent_edges = Rcpp::as<bool>(opts_list["latent_edges"]);
    if (opts_list.containsElementNamed("density")) p.density = Rcpp::as<bool>(opts_list["density"]);
    if (opts_list.containsElementNamed("aE")) p.aE = Rcpp::as<double>(opts_list["aE"]);
    if (opts_list.containsElementNamed("edge_count") && !Rf_isNull(opts_list["edge_count"])) {
        Rcpp::NumericVector ec = opts_list["edge_count"];
        if (ec.size() >= 4) {
            p.edge_count.kind = static_cast<int>(ec[0]);
            p.edge_count.aE = ec[1];
            p.edge_count.a = ec[2];
            p.edge_count.b = ec[3];
        }
    }
    if (opts_list.containsElementNamed("xdist")) p.xdist = Rcpp::as<bool>(opts_list["xdist"]);
    if (opts_list.containsElementNamed("nll_weight")) p.nll_weight = Rcpp::as<double>(opts_list["nll_weight"]);
    if (opts_list.containsElementNamed("xdist_uniform")) p.xdist_uniform = Rcpp::as<bool>(opts_list["xdist_uniform"]);
    if (opts_list.containsElementNamed("xl1")) p.xl1 = Rcpp::as<double>(opts_list["xl1"]);
    if (opts_list.containsElementNamed("xdelta")) p.xdelta = Rcpp::as<double>(opts_list["xdelta"]);
    if (opts_list.containsElementNamed("normal")) p.normal_prior = Rcpp::as<bool>(opts_list["normal"]);
    if (opts_list.containsElementNamed("mu")) p.normal_mu = Rcpp::as<double>(opts_list["mu"]);
    if (opts_list.containsElementNamed("sigma")) p.normal_sigma = Rcpp::as<double>(opts_list["sigma"]);

    auto read_bool_vec = [&](const char* nm, bool def) {
        std::vector<bool> v(q_t, def);
        if (opts_list.containsElementNamed(nm)) {
            Rcpp::LogicalVector lv = opts_list[nm];
            for (int l = 0; l < q_t; ++l) v[l] = (lv[l % lv.size()] != 0);
        }
        return v;
    };
    auto read_dbl_vec = [&](const char* nm, double def) {
        std::vector<double> v(q_t, def);
        if (opts_list.containsElementNamed(nm)) {
            Rcpp::NumericVector nv = opts_list[nm];
            for (int l = 0; l < q_t; ++l) v[l] = nv[l % nv.size()];
        }
        return v;
    };
    p.tdist = read_bool_vec("tdist", false);
    p.tdist_uniform = read_bool_vec("tdist_uniform", false);
    p.tl1 = read_dbl_vec("tl1", 1.0);
    p.tdelta = read_dbl_vec("tdelta", 1e-8);
    return p;
}

DynamicsEngine build_dynamics_engine(
    int model, int N, bool directed, bool self_loops,
    Rcpp::List s_list, Rcpp::NumericMatrix f_mat,
    bool has_zero, bool exposed, bool positive, double pslack,
    double xmin, double xmax, Rcpp::NumericVector tmin, Rcpp::NumericVector tmax,
    Rcpp::IntegerMatrix init_edges, Rcpp::NumericVector init_x,
    Rcpp::NumericMatrix init_theta, Rcpp::List bs_list,
    bool dc, bool dist, double q_max) {
    int q_t = init_theta.ncol();
    int sbm_L = static_cast<int>(bs_list.size());
    size_t qm = std::isinf(q_max) ? 5000 : static_cast<size_t>(q_max);
    std::vector<double> tmin_v(tmin.begin(), tmin.end());
    std::vector<double> tmax_v(tmax.begin(), tmax.end());
    DynamicsEngine eng(model, N, directed, self_loops, q_t, has_zero, exposed,
                       positive, pslack, xmin, xmax, tmin_v, tmax_v,
                       dc, dist, qm, sbm_L);
    if (model == DYN_PSEUDO_NORMAL && s_list.hasAttribute("gram")) {
        Rcpp::List gr = s_list.attr("gram");
        Rcpp::NumericMatrix cov_mat = gr["cov"];
        double n_eff = Rcpp::as<double>(gr["n_eff"]);
        Rcpp::NumericVector mean_vec = gr["mean"];
        eng.set_gram(cov_mat, n_eff, mean_vec);
    } else {
        eng.set_data(s_list, f_mat);
    }

    std::vector<std::tuple<int, int, double>> edges;
    edges.reserve(init_edges.nrow());
    for (int i = 0; i < init_edges.nrow(); ++i) {
        edges.emplace_back(init_edges(i, 0) - 1, init_edges(i, 1) - 1, init_x[i]);
    }
    std::vector<std::vector<double>> th(N, std::vector<double>(q_t, 0.0));
    for (int i = 0; i < N; ++i)
        for (int l = 0; l < q_t; ++l) th[i][l] = init_theta(i, l);

    std::vector<std::vector<int>> bs;
    bs.reserve(sbm_L);
    for (int l = 0; l < sbm_L; ++l) {
        Rcpp::IntegerVector x = bs_list[l];
        std::vector<int> v(x.size());
        for (R_xlen_t i = 0; i < x.size(); ++i) v[i] = x[i] - 1;
        bs.push_back(std::move(v));
    }
    eng.init_state(edges, th, bs);
    return eng;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List cpp_dynamics_entropy(
    int model, int N, bool directed, bool self_loops,
    Rcpp::List s_list, Rcpp::NumericMatrix f_mat,
    bool has_zero, bool exposed, bool positive, double pslack,
    double xmin, double xmax, Rcpp::NumericVector tmin, Rcpp::NumericVector tmax,
    Rcpp::IntegerMatrix init_edges, Rcpp::NumericVector init_x,
    Rcpp::NumericMatrix init_theta, Rcpp::List bs_list,
    bool dc, bool dist, Rcpp::List prior_opts, double q_max) {
    DynamicsEngine eng = build_dynamics_engine(
        model, N, directed, self_loops, s_list, f_mat, has_zero, exposed, positive,
        pslack, xmin, xmax, tmin, tmax, init_edges, init_x, init_theta, bs_list,
        dc, dist, q_max);
    PriorOpts opts = parse_prior_opts(prior_opts, init_theta.ncol());
    eng.set_nll_weight(opts.nll_weight);
    double nll = opts.latent_edges ? eng.data_nll() : 0.0;
    double g_pr = eng.geom_edge_prior(static_cast<long>(eng.weights().size()), opts);
    double x_pr = eng.x_prior(opts);
    double t_pr = eng.t_prior(opts);
    double sbm_s = opts.sbm ? eng.prior().entropy() : 0.0;
    return Rcpp::List::create(
        Rcpp::Named("total") = nll + g_pr + x_pr + t_pr + sbm_s,
        Rcpp::Named("nll") = nll,
        Rcpp::Named("geom_prior") = g_pr,
        Rcpp::Named("x_prior") = x_pr,
        Rcpp::Named("t_prior") = t_pr,
        Rcpp::Named("sbm") = sbm_s);
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_dynamics_check_moves(
    int model, int N, bool directed, bool self_loops,
    Rcpp::List s_list, Rcpp::NumericMatrix f_mat,
    bool has_zero, bool exposed, bool positive, double pslack,
    double xmin, double xmax, Rcpp::NumericVector tmin, Rcpp::NumericVector tmax,
    Rcpp::IntegerMatrix init_edges, Rcpp::NumericVector init_x,
    Rcpp::NumericMatrix init_theta, Rcpp::List bs_list,
    bool dc, bool dist, Rcpp::List prior_opts, int nmoves, double q_max) {
    DynamicsEngine eng = build_dynamics_engine(
        model, N, directed, self_loops, s_list, f_mat, has_zero, exposed, positive,
        pslack, xmin, xmax, tmin, tmax, init_edges, init_x, init_theta, bs_list,
        dc, dist, q_max);
    PriorOpts opts = parse_prior_opts(prior_opts, init_theta.ncol());
    eng.set_nll_weight(opts.nll_weight);
    Rng rng;
    Rcpp::NumericVector errs(nmoves);
    double S = eng.total_entropy(opts);
    for (int it = 0; it < nmoves; ++it) {
        double r = rng.unif();
        if (r < 0.5) {
            int u = static_cast<int>(rng.index(static_cast<size_t>(N)));
            int v = static_cast<int>(rng.index(static_cast<size_t>(N)));
            if (!self_loops && u == v) v = (v + 1) % N;
            bool cur = eng.has_edge(u, v);
            bool new_p = cur ? (rng.unif() < 0.5) : true;
            double new_w = 0.0;
            if (new_p) {
                if (model == DYN_EPIDEMICS) new_w = -0.1 - 1.5 * rng.unif();
                else new_w = (rng.unif() * 2.0 - 1.0) * 1.2;
                if (new_w == 0.0) new_w = 0.3;
            }
            double dS = eng.edge_move_dS(u, v, new_p, new_w, opts);
            if (!std::isfinite(dS)) continue;
            eng.apply_edge_move(u, v, new_p, new_w, opts);
            double S_new = eng.total_entropy(opts);
            errs[it] = std::abs(dS - (S_new - S));
            S = S_new;
        } else if (r < 0.8) {
            int i = static_cast<int>(rng.index(static_cast<size_t>(N)));
            int l = static_cast<int>(rng.index(static_cast<size_t>(eng.q_t())));
            double t_new = (model == DYN_EPIDEMICS) ? (-0.2 - 2.0 * rng.unif()) : (rng.unif() * 1.0 - 0.5);
            double dS = eng.theta_move_dS(i, l, t_new, opts);
            if (!std::isfinite(dS)) continue;
            eng.apply_theta_move(i, l, t_new);
            double S_new = eng.total_entropy(opts);
            errs[it] = std::abs(dS - (S_new - S));
            S = S_new;
        } else if (opts.sbm) {
            int v = static_cast<int>(rng.index(static_cast<size_t>(N)));
            int s = eng.prior().base().random_occupied(rng);
            int cur_g = eng.prior().base().group(v);
            if (s == cur_g) continue;
            if (eng.prior().base().size(cur_g) == 1 && !eng.prior().same_parent(0, cur_g, s)) continue;
            double dS = eng.prior().vertex_move_dS(v, s);
            eng.prior().vertex_move(v, s);
            double S_new = eng.total_entropy(opts);
            errs[it] = std::abs(dS - (S_new - S));
            S = S_new;
        }
    }
    return errs;
}

// [[Rcpp::export]]
Rcpp::List cpp_dynamics_reconstruct(
    int model, int N, bool directed, bool self_loops,
    Rcpp::List s_list, Rcpp::NumericMatrix f_mat,
    bool has_zero, bool exposed, bool positive, double pslack,
    double xmin, double xmax, Rcpp::NumericVector tmin, Rcpp::NumericVector tmax,
    Rcpp::IntegerMatrix init_edges, Rcpp::NumericVector init_x,
    Rcpp::NumericMatrix init_theta, Rcpp::List bs_list,
    bool dc, bool dist, Rcpp::List prior_opts,
    int niter, int nsamples, int burnin, int thin, double beta,
    int k_cand, double w_step, double t_step, double tol, double q_max,
    int refresh_every = 3, bool merge_split = true, double pold = 0.5,
    bool bisection = false, double pxu = 0.1, double ptu = 0.1) {
    DynamicsEngine eng = build_dynamics_engine(
        model, N, directed, self_loops, s_list, f_mat, has_zero, exposed, positive,
        pslack, xmin, xmax, tmin, tmax, init_edges, init_x, init_theta, bs_list,
        dc, dist, q_max);
    PriorOpts opts = parse_prior_opts(prior_opts, init_theta.ncol());
    eng.set_nll_weight(opts.nll_weight);
    Rng rng;
    std::vector<uint64_t> cands = eng.build_candidates(k_cand);

    double total_dS = 0.0;
    size_t nattempts = 0, nmoves = 0;
    std::vector<double> entropies;

    // From an empty graph, the first greedy sweep may add edges that only pay
    // off jointly (see greedy_sweep). Keep the empty graph with its node
    // parameters fitted as a fallback, so the greedy result is never worse
    // than not adding edges at all.
    const bool empty_start = (niter > 0) && opts.xdist && eng.weights().empty();
    std::unique_ptr<DynamicsEngine> eng_empty;
    double S_empty = INF;
    if (empty_start) {
        eng_empty = std::make_unique<DynamicsEngine>(eng);
        Rng rng_e;
        double prev_e = eng_empty->total_entropy(opts);
        double dS_e = 0.0;
        size_t na_e = 0, nm_e = 0;
        for (int it = 0; it < niter; ++it) {
            eng_empty->greedy_sweep(rng_e, cands, opts, false, dS_e, na_e, nm_e, false);
            eng_empty->refresh_quant_hists();
            double cur_e = eng_empty->total_entropy(opts);
            if (std::abs(prev_e - cur_e) < tol) { prev_e = cur_e; break; }
            prev_e = cur_e;
        }
        S_empty = prev_e;
    }

    // Phase 1: Greedy MAP optimization sweeps (when niter > 0)
    double prev_S = eng.total_entropy(opts);
    bool refreshed_this_iter = true;
    for (int it = 0; it < niter; ++it) {
        double step_dS = 0.0;
        eng.greedy_sweep(rng, cands, opts, true, step_dS, nattempts, nmoves);
        if (opts.sbm && merge_split && N > 1 &&
            (it == 0 || (it % 2 == 1) || it == niter - 1)) {
            eng.prior().merge_split_sweep(rng, step_dS, nattempts, nmoves);
        }
        total_dS += step_dS;
        eng.refresh_quant_hists();
        double cur_S = eng.total_entropy(opts);
        entropies.push_back(cur_S);
        if ((it & 3) == 0) Rcpp::checkUserInterrupt();

        bool periodic_refresh = (refresh_every > 0) && ((it + 1) % refresh_every == 0) && (it + 1 < niter);
        bool converged = (it >= 2 && std::abs(prev_S - cur_S) < tol && step_dS >= -tol);
        if (converged && (refresh_every <= 0 || refreshed_this_iter)) {
            break;
        }
        if ((periodic_refresh || (converged && !refreshed_this_iter)) && refresh_every > 0 && it + 1 < niter) {
            cands = eng.refresh_candidates(k_cand, rng, opts);
            refreshed_this_iter = true;
        } else {
            refreshed_this_iter = false;
        }
        prev_S = cur_S;
    }
    if (empty_start && eng_empty && S_empty < eng.total_entropy(opts) - 1e-9) {
        total_dS += S_empty - eng.total_entropy(opts);
        eng = std::move(*eng_empty);
        entropies.push_back(S_empty);
    }

    // Phase 2: Optional posterior MCMC sampling (when nsamples > 0)
    gt_hash_map<uint64_t, long> edge_cnt;
    gt_hash_map<uint64_t, double> edge_wsum, edge_w2sum;
    std::vector<std::vector<double>> th_sum(N, std::vector<double>(eng.q_t(), 0.0));
    std::vector<std::vector<double>> th_2sum(N, std::vector<double>(eng.q_t(), 0.0));

    Rcpp::List bs_samples = (nsamples > 0 && opts.sbm) ? Rcpp::List(nsamples) : Rcpp::List(0);

    if (nsamples > 0) {
        double beta_samp = std::isinf(beta) ? 1.0 : beta;
        for (int b = 0; b < burnin; ++b) {
            eng.mcmc_sweep(rng, beta_samp, cands, opts, w_step, t_step, true, total_dS, nattempts, nmoves,
                           pold, merge_split, bisection, pxu, ptu);
            if ((b & 7) == 0) Rcpp::checkUserInterrupt();
        }
        int thin_n = std::max(1, thin);
        for (int s = 0; s < nsamples; ++s) {
            for (int t = 0; t < thin_n; ++t) {
                eng.mcmc_sweep(rng, beta_samp, cands, opts, w_step, t_step, true, total_dS, nattempts, nmoves,
                               pold, merge_split, bisection, pxu, ptu);
            }
            for (const auto& [k, w] : eng.weights()) {
                edge_cnt[k] += 1;
                edge_wsum[k] += w;
                edge_w2sum[k] += w * w;
            }
            const auto& th = eng.theta();
            for (int i = 0; i < N; ++i) {
                for (int l = 0; l < eng.q_t(); ++l) {
                    th_sum[i][l] += th[i][l];
                    th_2sum[i][l] += th[i][l] * th[i][l];
                }
            }
            if (opts.sbm) {
                bs_samples[s] = eng.prior().export_bs();
            }
            entropies.push_back(eng.total_entropy(opts));
            if ((s & 7) == 0) Rcpp::checkUserInterrupt();
        }
    }

    // Export final MAP/MCMC edges
    const auto& fw = eng.weights();
    Rcpp::IntegerMatrix fin_edges(fw.size(), 2);
    Rcpp::NumericVector fin_x(fw.size());
    size_t fi = 0;
    for (const auto& [k, w] : fw) {
        auto [u, v] = unpack_key(k);
        fin_edges(fi, 0) = u + 1;
        fin_edges(fi, 1) = v + 1;
        fin_x[fi] = w;
        ++fi;
    }

    // Export final theta
    Rcpp::NumericMatrix fin_theta(N, eng.q_t());
    for (int i = 0; i < N; ++i)
        for (int l = 0; l < eng.q_t(); ++l) fin_theta(i, l) = eng.theta()[i][l];

    // Export marginal edges (if nsamples > 0, else MAP edges with prob = 1)
    size_t nm = (nsamples > 0) ? edge_cnt.size() : fw.size();
    Rcpp::IntegerVector m_u(nm), m_v(nm);
    Rcpp::NumericVector m_prob(nm), m_w(nm), m_wsd(nm);
    if (nsamples > 0) {
        size_t idx = 0;
        for (const auto& [k, cnt] : edge_cnt) {
            auto [u, v] = unpack_key(k);
            m_u[idx] = u + 1;
            m_v[idx] = v + 1;
            m_prob[idx] = static_cast<double>(cnt) / static_cast<double>(nsamples);
            double mw = edge_wsum[k] / static_cast<double>(cnt);
            double var = std::max(0.0, edge_w2sum[k] / static_cast<double>(cnt) - mw * mw);
            m_w[idx] = mw;
            m_wsd[idx] = std::sqrt(var);
            ++idx;
        }
    } else {
        size_t idx = 0;
        for (const auto& [k, w] : fw) {
            auto [u, v] = unpack_key(k);
            m_u[idx] = u + 1;
            m_v[idx] = v + 1;
            m_prob[idx] = 1.0;
            m_w[idx] = w;
            m_wsd[idx] = 0.0;
            ++idx;
        }
    }

    Rcpp::NumericMatrix th_mean(N, eng.q_t()), th_sd(N, eng.q_t());
    if (nsamples > 0) {
        for (int i = 0; i < N; ++i) {
            for (int l = 0; l < eng.q_t(); ++l) {
                double m = th_sum[i][l] / static_cast<double>(nsamples);
                double v = std::max(0.0, th_2sum[i][l] / static_cast<double>(nsamples) - m * m);
                th_mean(i, l) = m;
                th_sd(i, l) = std::sqrt(v);
            }
        }
    } else {
        th_mean = Rcpp::clone(fin_theta);
    }

    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("from") = m_u,
        Rcpp::Named("to") = m_v,
        Rcpp::Named("prob") = m_prob,
        Rcpp::Named("weight") = m_w,
        Rcpp::Named("weight_sd") = m_wsd,
        Rcpp::Named("final_edges") = fin_edges,
        Rcpp::Named("final_x") = fin_x,
        Rcpp::Named("final_theta") = fin_theta,
        Rcpp::Named("theta_mean") = th_mean,
        Rcpp::Named("theta_sd") = th_sd,
        Rcpp::Named("final_bs") = eng.prior().export_bs(),
        Rcpp::Named("bs_samples") = bs_samples,
        Rcpp::Named("entropies") = entropies,
        Rcpp::Named("entropy") = eng.total_entropy(opts),
        Rcpp::Named("nll") = eng.data_nll(),
        Rcpp::Named("dS") = total_dS,
        Rcpp::Named("nattempts") = static_cast<double>(nattempts),
        Rcpp::Named("nmoves") = static_cast<double>(nmoves));
    out["nbisect"] = static_cast<double>(eng.n_bisect());
    return out;
}

// ---------------------------------------------------------------------------
// Native C++ forward dynamical simulators

// [[Rcpp::export]]
Rcpp::IntegerMatrix cpp_sim_ising(
    SEXP pointer, Rcpp::NumericVector weights, Rcpp::NumericVector theta,
    int n_samples, int burnin, int thin, bool async_eq, bool has_zero,
    Rcpp::IntegerVector init_state) {
    Graph& graph = get_graph(pointer);
    const Adjacency& g = graph.adjacency;
    int N = static_cast<int>(boost::num_vertices(g));
    bool directed = graph.directed;

    std::vector<std::vector<std::pair<int, double>>> adj_in(N);
    auto er = boost::edges(g);
    int ei = 0;
    for (auto it = er.first; it != er.second; ++it, ++ei) {
        int u = static_cast<int>(boost::source(*it, g));
        int v = static_cast<int>(boost::target(*it, g));
        double w = weights[ei];
        adj_in[v].emplace_back(u, w);
        if (!directed && u != v) adj_in[u].emplace_back(v, w);
    }

    std::vector<int> s(N);
    for (int i = 0; i < N; ++i) s[i] = init_state[i];

    auto draw_spin = [&](double h) -> int {
        if (!has_zero) {
            double p_pos = 1.0 / (1.0 + std::exp(-2.0 * h));
            return (unif_rand() < p_pos) ? 1 : -1;
        }
        double l_neg = -h, l_zero = 0.0, l_pos = h;
        double mx = std::max({l_neg, l_zero, l_pos});
        double w_neg = std::exp(l_neg - mx), w_zero = std::exp(l_zero - mx), w_pos = std::exp(l_pos - mx);
        double u = unif_rand() * (w_neg + w_zero + w_pos);
        if (u < w_neg) return -1;
        if (u < w_neg + w_zero) return 0;
        return 1;
    };

    std::vector<int> s_next(N);
    auto do_step = [&]() {
        if (async_eq) {
            for (int k = 0; k < N; ++k) {
                int i = static_cast<int>(R_unif_index(static_cast<double>(N)));
                double h = theta[i];
                for (const auto& [j, w] : adj_in[i]) h += w * static_cast<double>(s[j]);
                s[i] = draw_spin(h);
            }
        } else {
            for (int i = 0; i < N; ++i) {
                double h = theta[i];
                for (const auto& [j, w] : adj_in[i]) h += w * static_cast<double>(s[j]);
                s_next[i] = draw_spin(h);
            }
            s.swap(s_next);
        }
    };

    for (int b = 0; b < burnin; ++b) do_step();
    Rcpp::IntegerMatrix out(N, n_samples);
    int thin_n = std::max(1, thin);
    for (int m = 0; m < n_samples; ++m) {
        if (m > 0) {
            for (int t = 0; t < thin_n; ++t) do_step();
        }
        for (int i = 0; i < N; ++i) out(i, m) = s[i];
        if ((m & 63) == 0) Rcpp::checkUserInterrupt();
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix cpp_sim_epidemics(
    SEXP pointer, Rcpp::NumericVector log1m_t, Rcpp::NumericVector spont,
    Rcpp::NumericVector gamma_rec, Rcpp::NumericVector mu_resusc,
    int n_steps, bool exposed, double expose_rate, Rcpp::IntegerVector init_state) {
    Graph& graph = get_graph(pointer);
    const Adjacency& g = graph.adjacency;
    int N = static_cast<int>(boost::num_vertices(g));
    bool directed = graph.directed;

    std::vector<std::vector<std::pair<int, double>>> adj_in(N);
    auto er = boost::edges(g);
    int ei = 0;
    for (auto it = er.first; it != er.second; ++it, ++ei) {
        int u = static_cast<int>(boost::source(*it, g));
        int v = static_cast<int>(boost::target(*it, g));
        double x = log1m_t[ei];  // log(1 - t_e) <= 0
        adj_in[v].emplace_back(u, x);
        if (!directed && u != v) adj_in[u].emplace_back(v, x);
    }

    std::vector<int> s(N), sn(N);
    for (int i = 0; i < N; ++i) s[i] = init_state[i];

    Rcpp::IntegerMatrix out(N, n_steps);
    for (int t = 0; t < n_steps; ++t) {
        for (int i = 0; i < N; ++i) out(i, t) = s[i];
        if (t + 1 == n_steps) break;
        for (int i = 0; i < N; ++i) {
            if (s[i] == 0) {
                double log_stay = std::log1p(-spont[i]);
                for (const auto& [j, x] : adj_in[i]) {
                    if (s[j] == 1) log_stay += x;
                }
                double p_inf = -std::expm1(log_stay);
                sn[i] = (unif_rand() < p_inf) ? (exposed ? -1 : 1) : 0;
            } else if (s[i] == -1) {
                sn[i] = (unif_rand() < expose_rate) ? 1 : -1;
            } else if (s[i] == 1) {
                if (gamma_rec[i] > 0.0 && unif_rand() < gamma_rec[i]) {
                    sn[i] = (mu_resusc[i] < 0.0) ? 0 : 2;  // -1 signals SIS (back to 0), >=0 signals SIR/SIRS (to 2)
                } else {
                    sn[i] = 1;
                }
            } else {
                sn[i] = (mu_resusc[i] > 0.0 && unif_rand() < mu_resusc[i]) ? 0 : 2;
            }
        }
        s.swap(sn);
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix cpp_sim_normal_dyn(
    SEXP pointer, Rcpp::NumericVector weights, Rcpp::NumericVector sigma,
    Rcpp::NumericVector mu, int n_samples, int burnin, int thin, int mode) {
    // mode: 0 = equilibrium Gibbs (PseudoNormal), 1 = Glauber sync, 2 = LinearNormal
    Graph& graph = get_graph(pointer);
    const Adjacency& g = graph.adjacency;
    int N = static_cast<int>(boost::num_vertices(g));
    bool directed = graph.directed;

    std::vector<std::vector<std::pair<int, double>>> adj_in(N);
    auto er = boost::edges(g);
    int ei = 0;
    for (auto it = er.first; it != er.second; ++it, ++ei) {
        int u = static_cast<int>(boost::source(*it, g));
        int v = static_cast<int>(boost::target(*it, g));
        double w = weights[ei];
        adj_in[v].emplace_back(u, w);
        if (!directed && u != v) adj_in[u].emplace_back(v, w);
    }

    std::vector<double> s(N), sn(N);
    for (int i = 0; i < N; ++i) s[i] = mu[i] + sigma[i] * norm_rand();

    auto do_step = [&]() {
        if (mode == 0) {
            for (int k = 0; k < N; ++k) {
                int i = static_cast<int>(R_unif_index(static_cast<double>(N)));
                double ws = 0.0;
                for (const auto& [j, w] : adj_in[i]) ws += w * s[j];
                double mc = mu[i] - sigma[i] * sigma[i] * ws;
                s[i] = mc + sigma[i] * norm_rand();
            }
        } else if (mode == 1) {
            for (int i = 0; i < N; ++i) {
                double ws = 0.0;
                for (const auto& [j, w] : adj_in[i]) ws += w * s[j];
                double mc = mu[i] - sigma[i] * sigma[i] * ws;
                sn[i] = mc + sigma[i] * norm_rand();
            }
            s.swap(sn);
        } else {
            for (int i = 0; i < N; ++i) {
                double ws = 0.0;
                for (const auto& [j, w] : adj_in[i]) ws += w * s[j];
                sn[i] = s[i] + ws + sigma[i] * norm_rand();
            }
            s.swap(sn);
        }
    };

    for (int b = 0; b < burnin; ++b) do_step();
    Rcpp::NumericMatrix out(N, n_samples);
    int thin_n = std::max(1, thin);
    for (int m = 0; m < n_samples; ++m) {
        if (m > 0) {
            for (int t = 0; t < thin_n; ++t) do_step();
        }
        for (int i = 0; i < N; ++i) out(i, m) = s[i];
        if ((m & 63) == 0) Rcpp::checkUserInterrupt();
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix cpp_sim_potts(
    SEXP pointer, Rcpp::NumericVector weights, Rcpp::NumericMatrix f_mat,
    Rcpp::NumericMatrix theta, int n_samples, int burnin, int thin, bool async_eq,
    Rcpp::IntegerVector init_state) {
    Graph& graph = get_graph(pointer);
    const Adjacency& g = graph.adjacency;
    int N = static_cast<int>(boost::num_vertices(g));
    int q = f_mat.nrow();
    bool directed = graph.directed;

    std::vector<std::vector<std::pair<int, double>>> adj_in(N);
    auto er = boost::edges(g);
    int ei = 0;
    for (auto it = er.first; it != er.second; ++it, ++ei) {
        int u = static_cast<int>(boost::source(*it, g));
        int v = static_cast<int>(boost::target(*it, g));
        double w = weights[ei];
        adj_in[v].emplace_back(u, w);
        if (!directed && u != v) adj_in[u].emplace_back(v, w);
    }

    std::vector<int> s(N), sn(N);
    for (int i = 0; i < N; ++i) s[i] = init_state[i];
    std::vector<double> probs(q);

    auto draw_cat = [&](int i) -> int {
        double mx = -INF;
        for (int r = 0; r < q; ++r) {
            double h = theta(i, r);
            for (const auto& [j, w] : adj_in[i]) h += w * f_mat(r, s[j]);
            probs[r] = h;
            if (h > mx) mx = h;
        }
        double tot = 0.0;
        for (int r = 0; r < q; ++r) { probs[r] = std::exp(probs[r] - mx); tot += probs[r]; }
        double u = unif_rand() * tot;
        double acc = 0.0;
        for (int r = 0; r < q; ++r) {
            acc += probs[r];
            if (u <= acc) return r;
        }
        return q - 1;
    };

    auto do_step = [&]() {
        if (async_eq) {
            for (int k = 0; k < N; ++k) {
                int i = static_cast<int>(R_unif_index(static_cast<double>(N)));
                s[i] = draw_cat(i);
            }
        } else {
            for (int i = 0; i < N; ++i) sn[i] = draw_cat(i);
            s.swap(sn);
        }
    };

    for (int b = 0; b < burnin; ++b) do_step();
    Rcpp::IntegerMatrix out(N, n_samples);
    int thin_n = std::max(1, thin);
    for (int m = 0; m < n_samples; ++m) {
        if (m > 0) {
            for (int t = 0; t < thin_n; ++t) do_step();
        }
        for (int i = 0; i < N; ++i) out(i, m) = s[i];
        if ((m & 63) == 0) Rcpp::checkUserInterrupt();
    }
    return out;
}
