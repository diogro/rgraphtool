// Native C++ flat and nested Ranked (ordered) stochastic block model engine
// matching graph-tool 3.9's RankedBlockState and
// NestedBlockState(base_state=RankedBlockState) to machine precision.
//
// References:
//   Peixoto, T. P. (2022). Ordered community detection in directed networks.
//   Physical Review E 106, 024305.
//
// Adapted from graph-tool (https://graph-tool.skewed.de), LGPL-3.0-or-later.

#include <Rcpp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <map>
#include <queue>
#include <utility>
#include <vector>

#include <boost/unordered/unordered_flat_map.hpp>
#include <boost/unordered/unordered_flat_set.hpp>

#include "graph_types.h"
#include "logq.h"
#include "nested_moves.h"

namespace {

constexpr double RK_INF = std::numeric_limits<double>::infinity();
constexpr double RK_LOG2 = 0.693147180559945309417232121458176568;

template <class K, class V>
using rk_hash_map = boost::unordered_flat_map<K, V>;
template <class K>
using rk_hash_set = boost::unordered_flat_set<K>;

struct RKMath {
    std::vector<double> lgam;
    std::vector<double> logi;

    void ensure(size_t n) {
        if (n < lgam.size()) return;
        size_t old = lgam.size();
        size_t sz = std::max<size_t>(n + 64, old * 2 + 64);
        lgam.resize(sz);
        logi.resize(sz);
        for (size_t i = old; i < sz; ++i) {
            lgam[i] = std::lgamma(static_cast<double>(i) + 1.0);
            logi[i] = (i > 0) ? std::log(static_cast<double>(i)) : 0.0;
        }
    }

    inline double lgam1(long n) const {
        if (n <= 1) return 0.0;
        if (static_cast<size_t>(n) < lgam.size()) return lgam[n];
        return std::lgamma(static_cast<double>(n) + 1.0);
    }

    inline double logn(long n) const {
        if (n <= 1) return 0.0;
        if (static_cast<size_t>(n) < logi.size()) return logi[n];
        return std::log(static_cast<double>(n));
    }

    inline double lbinom(int64_t n, int64_t k) const {
        if (k < 0 || n < 0 || k > n) return 0.0;
        if (k == 0 || k == n) return 0.0;
        if (static_cast<size_t>(n) < lgam.size())
            return lgam[n] - lgam[k] - lgam[n - k];
        return std::lgamma(static_cast<double>(n) + 1.0) -
               std::lgamma(static_cast<double>(k) + 1.0) -
               std::lgamma(static_cast<double>(n - k) + 1.0);
    }
};

RKMath& rkmath() {
    static RKMath m;
    return m;
}
// Shared log q(n, k) table (src/logq.h).
using RKLogQ = rgt_logq::LogQ;
inline RKLogQ& rklog_q() { return rgt_logq::shared(); }

size_t rk_q_cache_max(double q_max) {
    if (!std::isfinite(q_max) || q_max <= 0.0) return 10000;
    return std::min<size_t>(static_cast<size_t>(q_max), 10000);
}

struct RKRng {
    inline double unif() { return R::runif(0.0, 1.0); }
    inline size_t index(size_t n) {
        size_t i = static_cast<size_t>(std::floor(unif() * static_cast<double>(n)));
        return (i >= n) ? (n - 1) : i;
    }
    template <class Vec>
    void shuffle(Vec& v) {
        for (size_t i = v.size(); i > 1; --i) std::swap(v[i - 1], v[index(i)]);
    }
};

inline uint64_t rk_pack(int a, int b) {
    return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(b));
}

inline uint64_t rk_undir_pack(int a, int b) {
    if (a > b) std::swap(a, b);
    return rk_pack(a, b);
}

inline std::pair<int, int> rk_unpack(uint64_t key) {
    return {static_cast<int>(static_cast<uint32_t>(key >> 32)),
            static_cast<int>(static_cast<uint32_t>(key & 0xffffffffULL))};
}

// Exact graph-tool 3.9 distance-model helper functions (spec_base.hh lines 309-379)
inline long rk_floor_half(long m) { return m / 2; }
inline long rk_ceil_half(long m) { return (m + 1) / 2; }

inline long rk_edp(long ers, long mrs) {
    if (mrs <= 0) return 0;
    long fl = rk_floor_half(mrs);
    long ce = rk_ceil_half(mrs);
    long val = 0;
    if (ers <= fl) val += ers;
    if (ers >= ce) val += (mrs - ers);
    if (2 * ers == mrs) val -= ers;
    return val;
}

inline long rk_edm(long ers, long mrs) {
    if (mrs <= 0) return 0;
    long fl = rk_floor_half(mrs);
    long ce = rk_ceil_half(mrs);
    long val = 0;
    if (ers <= fl) val += (fl - ers);
    if (ers >= ce) val += (ers - ce);
    return val;
}

inline double rk_Sd(long edp, long edm) {
    const RKMath& M = rkmath();
    return M.lgam1(edp + edm + 1) - M.lgam1(edp) - M.lgam1(edm);
}

inline double rk_pair_orient_term(long ers, long mrs, bool distance, bool same_rank) {
    if (mrs <= 0) return 0.0;
    const RKMath& M = rkmath();
    if (!distance || same_rank) {
        return -M.lbinom(mrs, ers);
    }
    long fl = rk_floor_half(mrs);
    long ce = rk_ceil_half(mrs);
    double s = 0.0;
    if (ers < fl) s -= M.lbinom(fl, ers);
    if (ers > ce) s -= M.lbinom(mrs - ce, ers - ce);
    // graph-tool 4.2: with an odd count and no imbalance, the direction of
    // the remaining edge costs ln 2
    if ((mrs & 1L) && ers >= fl && ers <= ce) s += std::log(2.0);
    return s;
}

// ---------------------------------------------------------------------------
// Base-level directed Ranked SBM state (matches graph-tool 3.9 RankedBlockState)

class RankedState {
public:
    RankedState(const Graph& graph, bool distance, bool unique, long M_pos,
                bool dc, bool dist, bool is_top)
        : _N(static_cast<int>(boost::num_vertices(graph.adjacency))),
          _distance(distance), _unique(unique),
          _M(M_pos > 0 ? M_pos : std::max<long>(1, _N)),
          _dc(dc), _dist(dist), _is_top(is_top),
          _cap(std::max(2, _N)),
          _adj_out(_N), _adj_in(_N), _kout(_N, 0), _kin(_N, 0),
          _b(_N, 0), _u(_cap, 0), _wr(_cap, 0), _ep(_cap, 0), _em(_cap, 0),
          _occ_pos(_cap, -1), _empty_pos(_cap, -1),
          _members(_cap), _pos(_N, 0),
          _m(_cap),
          _h_out(dc && dist ? _cap : 0),
          _h_in(dc && dist ? _cap : 0),
          _sc_out(_cap, 0), _sc_in(_cap, 0), _sc_mark(_cap, 0) {
        if (!graph.directed)
            Rcpp::stop("RankedBlockState can only be used with directed graphs");
        _empty.reserve(_cap);
        for (int r = _cap - 1; r >= 0; --r) push_empty(r);
        for (int r = 0; r < _cap; ++r) _u[r] = r;

        _E = 0;
        rk_hash_map<uint64_t, long> emult;
        for (auto [it, end] = boost::edges(graph.adjacency); it != end; ++it) {
            int u = static_cast<int>(boost::source(*it, graph.adjacency));
            int v = static_cast<int>(boost::target(*it, graph.adjacency));
            _edges.push_back({u, v});
            _adj_out[u].push_back(v);
            _adj_in[v].push_back(u);
            _kout[u]++;
            _kin[v]++;
            ++_E;
            emult[rk_pack(u, v)]++;
        }

        rkmath().ensure(static_cast<size_t>(_N + _M + 2 * _E + 64));
        if (_dc && _dist)
            rklog_q().init(rgt_logq::table_size(static_cast<double>(_E), 5000));

        const RKMath& M = rkmath();
        _base_const = 0.0;
        for (const auto& [pk, mult] : emult) _base_const += M.lgam1(mult);
        if (_dc) {
            for (int v = 0; v < _N; ++v)
                _base_const -= M.lgam1(_kout[v]) + M.lgam1(_kin[v]);
        }
    }

    int N() const { return _N; }
    long E() const { return _E; }
    int B() const { return static_cast<int>(_occupied.size()); }
    bool distance() const { return _distance; }
    bool unique() const { return _unique; }
    long M() const { return _M; }
    bool is_top() const { return _is_top; }
    int group(int v) const { return _b[v]; }
    int size(int r) const { return _wr[r]; }
    long rank_of(int r) const { return _u[r]; }
    long out_degree(int v) const { return _kout[v]; }
    long in_degree(int v) const { return _kin[v]; }
    // Rank an empty group will have when it is next filled
    void set_empty_rank(int r, long new_u) { if (_wr[r] == 0) _u[r] = new_u; }
    const std::vector<int>& occupied() const { return _occupied; }
    const std::vector<int>& members(int r) const { return _members[r]; }
    const std::vector<int>& blocks() const { return _b; }
    const std::vector<long>& ranks() const { return _u; }
    const std::array<long, 4>& Es() const { return _Es; }
    int empty_group() const { return _empty.empty() ? -1 : _empty.back(); }
    int random_occupied(RKRng& rng) const { return _occupied[rng.index(_occupied.size())]; }

    long get_mrs(int r, int s) const {
        auto it = _m[r].find(s);
        return (it == _m[r].end()) ? 0 : it->second.out;
    }

    // With distance = TRUE and unique = TRUE graph-tool sets the rank of a
    // group to its label (spec_base.hh); `keep_u` keeps the ranks given
    // instead, for the snapshots of the search.
    void set_partition(const std::vector<int>& b, const std::vector<long>* u_in = nullptr,
                       bool keep_u = false) {
        for (int r : _occupied) {
            _wr[r] = 0;
            _ep[r] = 0;
            _em[r] = 0;
            _members[r].clear();
            _occ_pos[r] = -1;
            _m[r].clear();
            if (_dc && _dist) {
                _h_out[r].clear();
                _h_in[r].clear();
            }
        }
        _occupied.clear();
        _empty.clear();
        _empty_pos.assign(_cap, -1);
        for (int r = _cap - 1; r >= 0; --r) push_empty(r);
        _Es = {0, 0, 0, 0};
        _ed.clear();
        _Dp = 0;
        _Dm = 0;

        for (int r = 0; r < _cap; ++r) _u[r] = r;
        if (u_in != nullptr) {
            for (size_t i = 0; i < u_in->size() && i < static_cast<size_t>(_cap); ++i)
                _u[i] = (*u_in)[i];
        }
        if (_distance && _unique && !keep_u) {
            for (int r = 0; r < _cap; ++r) _u[r] = r;
        }

        for (int v = 0; v < _N; ++v) {
            int r = b[v];
            _b[v] = r;
            add_member(v, r);
            _ep[r] += _kout[v];
            _em[r] += _kin[v];
            if (_dc && _dist) {
                _h_out[r][_kout[v]]++;
                _h_in[r][_kin[v]]++;
            }
        }

        for (const auto& e : _edges) {
            int r = _b[e.first], s = _b[e.second];
            _m[r][s].out++;
            _m[s][r].in++;
            _Es[stream_dir(r, s)]++;
            if (r == s) _Es[3]++;
        }

        if (_distance) rebuild_distance_stats();
    }

    // Recompute the edge counts by direction and the distance-based stats
    // (_ed, _Dp, _Dm) from the block graph and the ranks
    void rebuild_rank_stats() {
        _Es = {0, 0, 0, 0};
        for (int r : _occupied) {
            for (const auto& [s, mm] : _m[r]) {
                _Es[stream_dir(r, s)] += mm.out;
                if (r == s) _Es[3] += mm.out;
            }
        }
        if (_distance) rebuild_distance_stats();
    }

    void rebuild_distance_stats() {
        _ed.clear();
        _Dp = 0;
        _Dm = 0;
        for_each_pair([&](int r, int s, long ers, long esr) {
            long d = std::abs(_u[r] - _u[s]);
            if (d == 0) return;
            long eab = (_u[r] < _u[s]) ? ers : esr;
            long m = ers + esr;
            auto& entry = _ed[d];
            entry.first += rk_edp(eab, m);
            entry.second += rk_edm(eab, m);
            if (eab < rk_floor_half(m)) _Dp++;
            if (eab > rk_ceil_half(m)) _Dm++;
        });
    }

    // Give the occupied groups new ranks. The new ranks must keep the order
    // and the ties of the old ones, so that the direction of every edge
    // stays. Without distances the description length does not change; with
    // them the distance terms are recomputed.
    void assign_ranks_same_order(const std::vector<int>& groups, const std::vector<long>& new_u) {
        for (size_t i = 0; i < groups.size(); ++i) _u[groups[i]] = new_u[i];
        if (_distance) rebuild_distance_stats();
    }

    // RankedBlockState description length (graph-tool 4.2)
    double entropy(bool include_label_dl = true) const {
        const RKMath& M = rkmath();
        long Bn = B();
        double S = _base_const;

        // 1. Base directed BlockState (with edges_dl = FALSE)
        if (_N > 0) {
            S += M.logn(_N) + M.lbinom(_N - 1, Bn - 1) + M.lgam1(_N);
            for (int r : _occupied) S -= M.lgam1(_wr[r]);
        }
        for (int r : _occupied) {
            if (_dc) {
                S += M.lgam1(_ep[r]) + M.lgam1(_em[r]) + deg_dl_group(r);
            } else {
                S += static_cast<double>(_ep[r] + _em[r]) * M.logn(_wr[r]);
            }
        }
        for (int r : _occupied) {
            for (const auto& [s, mm] : _m[r]) S -= M.lgam1(mm.out);
        }

        // 2. Ranked edges_dl replacement (always active!)
        if (_is_top) {
            int64_t E_tot = _Es[0] + _Es[1] + _Es[2];
            int64_t P_undir = int64_t(Bn) * (Bn + 1) / 2;
            if (E_tot > 0) S += M.lbinom(P_undir + E_tot - 1, E_tot);
        }
        if (!_distance) S += rk_Sd(_Es[0], _Es[2]);
        S += static_cast<double>(_Es[1] - _Es[3]) * RK_LOG2;

        // Pair orientation terms, once for each pair of distinct groups
        for_each_pair([&](int r, int s, long ers, long esr) {
            bool same = (_u[r] == _u[s]);
            long eab = (!same && _u[r] > _u[s]) ? esr : ers;
            S += rk_pair_orient_term(eab, ers + esr, _distance, same);
        });

        if (_distance) {
            for (const auto& [d, ep_em] : _ed)
                S += rk_Sd(ep_em.first, ep_em.second);
            S += rk_Sd(_Dp, _Dm);
        }

        // 3. Positions DL (graph-tool 4.2): a multiset of B positions among M
        // if they need not be unique; with unique positions in the
        // distance-based version they are the labels, B distinct values among N.
        if (include_label_dl) {
            if (!_unique) S += M.lbinom(_M + Bn - 1, Bn);
            else if (_distance) S += M.lbinom(_N, Bn);
        }
        return S;
    }

    // Exact O(deg(v)) incremental virtual_move(v, s)
    double virtual_move(int v, int s) const {
        int r = _b[v];
        if (r == s) return 0.0;
        return compute_move_delta(v, r, s, _scratch_buf);
    }

    double move(int v, int s) {
        int r = _b[v];
        if (r == s) return 0.0;
        double dS = compute_move_delta(v, r, s, _scratch_buf);
        apply_move(v, r, s, _scratch_buf);
        return dS;
    }

    void apply_last_virtual_move(int v, int s) {
        int r = _b[v];
        if (r == s) return;
        apply_move(v, r, s, _scratch_buf);
    }

    // Change of the description length when all of group r joins group t
    // (which keeps its rank), in O(number of groups next to r)
    double virtual_merge(int r, int t) const {
        if (r == t || _wr[r] == 0) return 0.0;
        return compute_merge_delta(r, t, _merge_buf);
    }

    double merge(int r, int t) {
        if (r == t || _wr[r] == 0) return 0.0;
        double dS = compute_merge_delta(r, t, _merge_buf);
        apply_merge(r, t, _merge_buf);
        return dS;
    }

    // Groups t != r with an edge to or from r, with the two edge counts
    struct Nbr { int t; long out, in; };
    const std::vector<Nbr>& neighbours(int r) const {
        _nb.clear();
        for (const auto& [t, mm] : _m[r])
            if (t != r) _nb.push_back({t, mm.out, mm.in});
        return _nb;
    }

    // Exact O(deg_bg(r)) incremental rank relabeling: set _u[r] = new_u
    double relabel_group_dS(int r, long new_u) const {
        long old_u = _u[r];
        if (old_u == new_u || _wr[r] == 0) return 0.0;
        const auto& nbrs = neighbours(r);
        if (nbrs.empty()) return 0.0;

        std::array<long, 4> dE = {0, 0, 0, 0};
        double dS = 0.0;
        auto& ed_d = _rl_ed;
        if (_distance) ed_d.clear();
        long dDp = 0, dDm = 0;

        for (const auto& nb : nbrs) {
            long ert = nb.out;
            long etr = nb.in;
            long m = ert + etr;
            long ut = _u[nb.t];

            int sd_rt0 = udir(old_u, ut), sd_tr0 = udir(ut, old_u);
            int sd_rt1 = udir(new_u, ut), sd_tr1 = udir(ut, new_u);
            dE[sd_rt0] -= ert; dE[sd_tr0] -= etr;
            dE[sd_rt1] += ert; dE[sd_tr1] += etr;

            if (_distance) {
                long d0 = std::abs(old_u - ut);
                long d1 = std::abs(new_u - ut);
                // Old pair orientation contribution
                bool same0 = (d0 == 0);
                long eab0 = (!same0 && old_u > ut) ? etr : ert;
                dS -= rk_pair_orient_term(eab0, m, true, same0);
                if (!same0) {
                    ed_d[d0].first -= rk_edp(eab0, m);
                    ed_d[d0].second -= rk_edm(eab0, m);
                    if (eab0 < rk_floor_half(m)) dDp--;
                    if (eab0 > rk_ceil_half(m)) dDm--;
                }
                // New pair orientation contribution
                bool same1 = (d1 == 0);
                long eab1 = (!same1 && new_u > ut) ? etr : ert;
                dS += rk_pair_orient_term(eab1, m, true, same1);
                if (!same1) {
                    ed_d[d1].first += rk_edp(eab1, m);
                    ed_d[d1].second += rk_edm(eab1, m);
                    if (eab1 < rk_floor_half(m)) dDp++;
                    if (eab1 > rk_ceil_half(m)) dDm++;
                }
            }
        }

        if (!_distance) {
            dS += rk_Sd(_Es[0] + dE[0], _Es[2] + dE[2]) - rk_Sd(_Es[0], _Es[2]);
        } else {
            for (const auto& [d, dd] : ed_d) {
                auto it = _ed.find(d);
                long ep0 = (it == _ed.end()) ? 0 : it->second.first;
                long em0 = (it == _ed.end()) ? 0 : it->second.second;
                dS += rk_Sd(ep0 + dd.first, em0 + dd.second) - rk_Sd(ep0, em0);
            }
            dS += rk_Sd(_Dp + dDp, _Dm + dDm) - rk_Sd(_Dp, _Dm);
        }
        dS += static_cast<double>(dE[1]) * RK_LOG2;
        return dS;
    }

    double relabel_group(int r, long new_u) {
        long old_u = _u[r];
        if (old_u == new_u || _wr[r] == 0) return 0.0;
        double dS = relabel_group_dS(r, new_u);

        const auto& nbrs = neighbours(r);
        for (const auto& nb : nbrs) {
            long ert = nb.out;
            long etr = nb.in;
            long m = ert + etr;
            long ut = _u[nb.t];
            _Es[udir(old_u, ut)] -= ert;
            _Es[udir(ut, old_u)] -= etr;
            _Es[udir(new_u, ut)] += ert;
            _Es[udir(ut, new_u)] += etr;
            if (_distance) {
                long d0 = std::abs(old_u - ut);
                long d1 = std::abs(new_u - ut);
                if (d0 > 0) {
                    long eab0 = (old_u > ut) ? etr : ert;
                    auto& e0 = _ed[d0];
                    e0.first -= rk_edp(eab0, m);
                    e0.second -= rk_edm(eab0, m);
                    if (e0.first == 0 && e0.second == 0) _ed.erase(d0);
                    if (eab0 < rk_floor_half(m)) _Dp--;
                    if (eab0 > rk_ceil_half(m)) _Dm--;
                }
                if (d1 > 0) {
                    long eab1 = (new_u > ut) ? etr : ert;
                    auto& e1 = _ed[d1];
                    e1.first += rk_edp(eab1, m);
                    e1.second += rk_edm(eab1, m);
                    if (eab1 < rk_floor_half(m)) _Dp++;
                    if (eab1 > rk_ceil_half(m)) _Dm++;
                }
            }
        }
        _u[r] = new_u;
        return dS;
    }

    // Swap ranks of two occupied groups r and s (valid even when unique=TRUE!)
    double swap_group_ranks_dS(int r, int s) {
        if (r == s || _u[r] == _u[s]) return 0.0;
        long ur = _u[r], us = _u[s];
        double dS1 = relabel_group(r, us);
        double dS2 = relabel_group(s, ur);
        relabel_group(s, us);
        relabel_group(r, ur);
        return dS1 + dS2;
    }

    double swap_group_ranks(int r, int s) {
        if (r == s || _u[r] == _u[s]) return 0.0;
        long ur = _u[r], us = _u[s];
        double dS1 = relabel_group(r, us);
        double dS2 = relabel_group(s, ur);
        return dS1 + dS2;
    }

    // Peixoto neighbor-based ergodic proposal
    int sample_group(int v, double c, RKRng& rng) const {
        if (_occupied.empty()) return 0;
        size_t dout = _adj_out[v].size(), din = _adj_in[v].size();
        size_t deg = dout + din;
        if (deg == 0 || std::isinf(c))
            return _occupied[rng.index(_occupied.size())];
        size_t idx = rng.index(deg);
        int nbr = (idx < dout) ? _adj_out[v][idx] : _adj_in[v][idx - dout];
        int t = _b[nbr];
        long kt = _ep[t] + _em[t];
        double B_act = static_cast<double>(_occupied.size());
        if (c > 0.0) {
            double p_rand = (c * B_act) / (static_cast<double>(kt) + c * B_act);
            if (rng.unif() < p_rand)
                return _occupied[rng.index(_occupied.size())];
        }
        double u = rng.unif() * static_cast<double>(kt);
        double acc = 0.0;
        for (const auto& [s, mm] : _m[t]) {
            acc += static_cast<double>(mm.out + mm.in);
            if (u <= acc) return s;
        }
        return _occupied[rng.index(_occupied.size())];
    }

    // The proposal of graph-tool's searches: the group of a random
    // neighbour of a random neighbour of v. Not the distribution of
    // sample_group(), which the samplers need.
    int sample_group_fast(int v, double c, RKRng& rng) const {
        size_t deg = _adj_out[v].size() + _adj_in[v].size();
        if (deg == 0) return _occupied[rng.index(_occupied.size())];
        int w = random_neighbour(v, rng);
        if (c > 0.0) {
            int t = _b[w];
            double B_act = static_cast<double>(_occupied.size());
            double p_rand = (c * B_act) / (static_cast<double>(_ep[t] + _em[t]) + c * B_act);
            if (rng.unif() < p_rand) return _occupied[rng.index(_occupied.size())];
        }
        return _b[random_neighbour(w, rng)];
    }

    double move_prob(int v, int s, double c) const {
        if (_occupied.empty()) return 0.0;
        size_t dout = _adj_out[v].size(), din = _adj_in[v].size();
        size_t deg = dout + din;
        double B_act = static_cast<double>(_occupied.size());
        if (deg == 0 || std::isinf(c)) return 1.0 / B_act;
        double prob = 0.0;
        auto add_nbr = [&](int nbr) {
            int t = _b[nbr];
            long kt = _ep[t] + _em[t];
            long m_ts = 0;
            auto it1 = _m[t].find(s);
            if (it1 != _m[t].end()) m_ts = it1->second.out + it1->second.in;
            prob += (static_cast<double>(m_ts) + c) / (static_cast<double>(kt) + c * B_act);
        };
        for (int nbr : _adj_out[v]) add_nbr(nbr);
        for (int nbr : _adj_in[v]) add_nbr(nbr);
        return prob / static_cast<double>(deg);
    }

    // Export contiguous 1-based blocks and matching per-block ranks u[1..B]
    std::pair<Rcpp::IntegerVector, Rcpp::NumericVector> external_blocks_and_u() const {
        std::vector<int> occ = _occupied;
        std::sort(occ.begin(), occ.end());
        std::vector<int> gmap(_cap, 0);
        Rcpp::NumericVector u_out(occ.size());
        for (size_t i = 0; i < occ.size(); ++i) {
            gmap[occ[i]] = static_cast<int>(i) + 1;
            u_out[i] = static_cast<double>(_u[occ[i]]);
        }
        Rcpp::IntegerVector b_out(_N);
        for (int v = 0; v < _N; ++v) b_out[v] = gmap[_b[v]];
        return {b_out, u_out};
    }

    // Export undirected block graph edges (1-based lower blocks 0..B-1) for upper nested levels
    int coarsen_undirected(std::vector<std::tuple<int, int, long>>& out_edges) const {
        std::vector<int> occ = _occupied;
        std::sort(occ.begin(), occ.end());
        std::vector<int> gmap(_cap, 0);
        for (size_t i = 0; i < occ.size(); ++i) gmap[occ[i]] = static_cast<int>(i);

        out_edges.clear();
        for (int r : occ) {
            for (const auto& [s, mm] : _m[r]) {
                if (r == s) out_edges.emplace_back(gmap[r], gmap[r], mm.out);
                else if (r < s) out_edges.emplace_back(gmap[r], gmap[s], mm.out + mm.in);
            }
        }
        return static_cast<int>(occ.size());
    }

private:
    struct PairDelta {
        int a = 0, b = 0;  // directed pair of groups (a, b)
        long dm = 0;
    };

    struct MoveBuf {
        std::vector<PairDelta> pdeltas;
        std::array<long, 4> dE = {0, 0, 0, 0};
        rk_hash_map<long, std::pair<long, long>> ed_d;
        long dDp = 0, dDm = 0;
    };

    int _N;
    bool _distance, _unique;
    long _M;
    bool _dc, _dist, _is_top;
    int _cap;
    long _E = 0;
    double _base_const = 0.0;

    std::vector<std::pair<int, int>> _edges;
    std::vector<std::vector<int>> _adj_out, _adj_in;
    std::vector<long> _kout, _kin;

    std::vector<int> _b;
    std::vector<long> _u;
    std::vector<int> _wr;
    std::vector<long> _ep, _em;
    std::vector<int> _occ_pos, _occupied, _empty, _empty_pos;
    std::vector<std::vector<int>> _members;
    std::vector<int> _pos;

    // edge counts between groups: _m[r][s] = {edges r -> s, edges s -> r}
    struct MM { long out = 0, in = 0; };
    std::vector<rk_hash_map<int, MM>> _m;
    std::array<long, 4> _Es = {0, 0, 0, 0};
    rk_hash_map<long, std::pair<long, long>> _ed;
    long _Dp = 0, _Dm = 0;

    std::vector<rk_hash_map<long, long>> _h_out, _h_in;
    mutable MoveBuf _scratch_buf, _merge_buf;
    // scratch, all zero between calls: edges of the moved nodes to and from
    // each group, and the groups touched
    mutable std::vector<long> _sc_out, _sc_in;
    mutable std::vector<char> _sc_mark;
    mutable std::vector<int> _sc_list;
    mutable std::vector<Nbr> _nb;
    mutable rk_hash_map<long, std::pair<long, long>> _rl_ed;

    static inline int udir(long x, long y) {
        if (x < y) return 0;   // upstream
        if (x > y) return 2;   // downstream
        return 1;              // lateral
    }

    inline int stream_dir(int r, int s) const { return udir(_u[r], _u[s]); }

    // f(r, s, e_rs, e_sr) once for each pair of distinct groups with an edge
    template <class F>
    void for_each_pair(F&& f) const {
        for (int r : _occupied) {
            for (const auto& [s, mm] : _m[r])
                if (r < s) f(r, s, mm.out, mm.in);
        }
    }

    double deg_dl_group(int r) const {
        if (!_dc || _wr[r] == 0) return 0.0;
        const RKMath& M = rkmath();
        long n = _wr[r];
        if (!_dist) {
            return M.lbinom(n + _ep[r] - 1, _ep[r]) + M.lbinom(n + _em[r] - 1, _em[r]);
        }
        const RKLogQ& q = rklog_q();
        double s = q(_ep[r], n) + M.lgam1(n) + q(_em[r], n) + M.lgam1(n);
        for (const auto& [dk, cnt] : _h_out[r]) s -= M.lgam1(cnt);
        for (const auto& [dk, cnt] : _h_in[r]) s -= M.lgam1(cnt);
        return s;
    }

    // Degree description length of a group of n nodes with ep out- and em
    // in-stubs, without the term of the degree histogram
    double deg_dl_base(long n, long ep, long em) const {
        if (n <= 0) return 0.0;
        const RKMath& M = rkmath();
        if (!_dist) return M.lbinom(n + ep - 1, ep) + M.lbinom(n + em - 1, em);
        const RKLogQ& q = rklog_q();
        return q(ep, n) + M.lgam1(n) + q(em, n) + M.lgam1(n);
    }

    double deg_dl_delta_group(int r, long n0, long n1, long ep0, long ep1,
                              long em0, long em1, long ko_v, long ki_v, long dcnt) const {
        if (!_dc) return 0.0;
        const RKMath& M = rkmath();
        double d = deg_dl_base(n1, ep1, em1) - deg_dl_base(n0, ep0, em0);
        if (!_dist) return d;
        auto ito = _h_out[r].find(ko_v);
        long co0 = (ito == _h_out[r].end()) ? 0 : ito->second;
        auto iti = _h_in[r].find(ki_v);
        long ci0 = (iti == _h_in[r].end()) ? 0 : iti->second;
        return d - (M.lgam1(co0 + dcnt) - M.lgam1(co0))
                 - (M.lgam1(ci0 + dcnt) - M.lgam1(ci0));
    }

    inline int random_neighbour(int v, RKRng& rng) const {
        size_t dout = _adj_out[v].size();
        size_t idx = rng.index(dout + _adj_in[v].size());
        return (idx < dout) ? _adj_out[v][idx] : _adj_in[v][idx - dout];
    }

    inline void touch(int t) const {
        if (!_sc_mark[t]) { _sc_mark[t] = 1; _sc_list.push_back(t); }
    }

    // Terms that depend on the number of groups
    double B_delta(long B0, long B1) const {
        if (B0 == B1) return 0.0;
        const RKMath& M = rkmath();
        double dS = M.lbinom(_N - 1, B1 - 1) - M.lbinom(_N - 1, B0 - 1);
        if (_is_top && _E > 0) {
            int64_t p0 = int64_t(B0) * (B0 + 1) / 2;
            int64_t p1 = int64_t(B1) * (B1 + 1) / 2;
            dS += M.lbinom(p1 + _E - 1, _E) - M.lbinom(p0 + _E - 1, _E);
        }
        if (_distance && _unique) dS += M.lbinom(_N, B1) - M.lbinom(_N, B0);
        if (!_unique) dS += M.lbinom(_M + B1 - 1, B1) - M.lbinom(_M + B0 - 1, B0);
        return dS;
    }

    // Edge terms of moving a set of nodes from group r to group s. On entry
    // _sc_out[x] (_sc_in[x]) holds the edges from the set to (to the set
    // from) the nodes of group x that stay where they are, the groups with
    // such edges are in _sc_list, and L is the number of edges inside the
    // set. Fills buf and clears the scratch.
    double edge_delta(int r, int s, long L, MoveBuf& buf) const {
        const RKMath& M = rkmath();
        auto& pds = buf.pdeltas;
        pds.clear();
        buf.dE = {0, 0, 0, 0};
        if (_distance) buf.ed_d.clear();
        buf.dDp = 0;
        buf.dDm = 0;
        double dS = 0.0;

        // Without distances the terms of a pair of distinct groups add up
        // to -ln (m_ab + m_ba)!, which pair_change() takes care of.
        const bool split_terms = _distance;
        auto dir_change = [&](int a, int b, long m0, long dm) {
            if (dm == 0) return;
            if (split_terms || a == b) dS -= M.lgam1(m0 + dm) - M.lgam1(m0);
            buf.dE[udir(_u[a], _u[b])] += dm;
            if (a == b) buf.dE[3] += dm;
            pds.push_back({a, b, dm});
        };
        // pair of distinct groups {a, b}: counts a -> b and b -> a, and
        // their changes
        auto pair_change = [&](int a, int b, long mab, long mba, long dab, long dba) {
            if (dab == 0 && dba == 0) return;
            if (!split_terms) {
                if (dab + dba != 0) dS -= M.lgam1(mab + mba + dab + dba) - M.lgam1(mab + mba);
                return;
            }
            long ua = _u[a], ub = _u[b];
            bool same = (ua == ub);
            long e0 = mab, de = dab;
            if (!same && ua > ub) { e0 = mba; de = dba; }
            long m0 = mab + mba, m1 = m0 + dab + dba;
            long e1 = e0 + de;
            dS += rk_pair_orient_term(e1, m1, _distance, same) -
                  rk_pair_orient_term(e0, m0, _distance, same);
            if (_distance && !same) {
                auto& dd = buf.ed_d[std::abs(ua - ub)];
                dd.first += rk_edp(e1, m1) - rk_edp(e0, m0);
                dd.second += rk_edm(e1, m1) - rk_edm(e0, m0);
                buf.dDp += (e1 < rk_floor_half(m1) ? 1 : 0) - (e0 < rk_floor_half(m0) ? 1 : 0);
                buf.dDm += (e1 > rk_ceil_half(m1) ? 1 : 0) - (e0 > rk_ceil_half(m0) ? 1 : 0);
            }
        };
        auto find = [](const rk_hash_map<int, MM>& mp, int k) -> MM {
            auto it = mp.find(k);
            return (it == mp.end()) ? MM() : it->second;
        };
        const auto& mr = _m[r];
        const auto& ms = _m[s];

        for (int x : _sc_list) {
            long ko = _sc_out[x], ki = _sc_in[x];
            _sc_out[x] = 0;
            _sc_in[x] = 0;
            _sc_mark[x] = 0;
            if (x == r || x == s) {
                // handled below; keep the counts
                if (x == r) { _kr_out = ko; _kr_in = ki; }
                else { _ks_out = ko; _ks_in = ki; }
                continue;
            }
            MM rx = find(mr, x), sx = find(ms, x);
            dir_change(r, x, rx.out, -ko);
            dir_change(x, r, rx.in, -ki);
            dir_change(s, x, sx.out, ko);
            dir_change(x, s, sx.in, ki);
            pair_change(r, x, rx.out, rx.in, -ko, -ki);
            pair_change(s, x, sx.out, sx.in, ko, ki);
        }
        _sc_list.clear();
        long ko_r = _kr_out, ki_r = _kr_in, ko_s = _ks_out, ki_s = _ks_in;
        _kr_out = _kr_in = _ks_out = _ks_in = 0;

        MM rs = find(mr, s);
        long m_rs = rs.out, m_sr = rs.in;
        long d_rs = ki_r - ko_s, d_sr = ko_r - ki_s;
        dir_change(r, r, find(mr, r).out, -(ko_r + ki_r + L));
        dir_change(s, s, find(ms, s).out, ko_s + ki_s + L);
        dir_change(r, s, m_rs, d_rs);
        dir_change(s, r, m_sr, d_sr);
        pair_change(r, s, m_rs, m_sr, d_rs, d_sr);

        if (!_distance) {
            if (buf.dE[0] != 0 || buf.dE[2] != 0)
                dS += rk_Sd(_Es[0] + buf.dE[0], _Es[2] + buf.dE[2]) - rk_Sd(_Es[0], _Es[2]);
        } else {
            for (const auto& [d, dd] : buf.ed_d) {
                if (dd.first == 0 && dd.second == 0) continue;
                auto it = _ed.find(d);
                long ep0 = (it == _ed.end()) ? 0 : it->second.first;
                long em0 = (it == _ed.end()) ? 0 : it->second.second;
                dS += rk_Sd(ep0 + dd.first, em0 + dd.second) - rk_Sd(ep0, em0);
            }
            dS += rk_Sd(_Dp + buf.dDp, _Dm + buf.dDm) - rk_Sd(_Dp, _Dm);
        }
        dS += static_cast<double>(buf.dE[1] - buf.dE[3]) * RK_LOG2;
        return dS;
    }
    mutable long _kr_out = 0, _kr_in = 0, _ks_out = 0, _ks_in = 0;

    double compute_move_delta(int v, int r, int s, MoveBuf& buf) const {
        const RKMath& M = rkmath();
        long L = 0;
        for (int u : _adj_out[v]) {
            if (u == v) { ++L; continue; }
            int t = _b[u];
            touch(t);
            _sc_out[t]++;
        }
        for (int u : _adj_in[v]) {
            if (u == v) continue;
            int t = _b[u];
            touch(t);
            _sc_in[t]++;
        }

        long wr_r0 = _wr[r], wr_r1 = wr_r0 - 1;
        long wr_s0 = _wr[s], wr_s1 = wr_s0 + 1;
        long B0 = B();
        long B1 = B0 - (wr_r1 == 0 ? 1 : 0) + (wr_s0 == 0 ? 1 : 0);

        double dS = B_delta(B0, B1);
        dS -= (M.lgam1(wr_r1) - M.lgam1(wr_r0)) + (M.lgam1(wr_s1) - M.lgam1(wr_s0));

        // Vertex/group degree + degree DL
        long ko = _kout[v], ki = _kin[v];
        long ep_r0 = _ep[r], ep_r1 = ep_r0 - ko;
        long ep_s0 = _ep[s], ep_s1 = ep_s0 + ko;
        long em_r0 = _em[r], em_r1 = em_r0 - ki;
        long em_s0 = _em[s], em_s1 = em_s0 + ki;
        if (_dc) {
            dS += (M.lgam1(ep_r1) - M.lgam1(ep_r0)) + (M.lgam1(ep_s1) - M.lgam1(ep_s0));
            dS += (M.lgam1(em_r1) - M.lgam1(em_r0)) + (M.lgam1(em_s1) - M.lgam1(em_s0));
            dS += deg_dl_delta_group(r, wr_r0, wr_r1, ep_r0, ep_r1, em_r0, em_r1, ko, ki, -1);
            dS += deg_dl_delta_group(s, wr_s0, wr_s1, ep_s0, ep_s1, em_s0, em_s1, ko, ki, +1);
        } else {
            long dr0 = ep_r0 + em_r0, dr1 = ep_r1 + em_r1;
            long ds0 = ep_s0 + em_s0, ds1 = ep_s1 + em_s1;
            dS += (wr_r1 > 0 ? dr1 * M.logn(wr_r1) : 0.0) - dr0 * M.logn(wr_r0);
            dS += ds1 * M.logn(wr_s1) - (wr_s0 > 0 ? ds0 * M.logn(wr_s0) : 0.0);
        }
        return dS + edge_delta(r, s, L, buf);
    }

    // All of r (occupied) joins t (occupied, t != r)
    double compute_merge_delta(int r, int t, MoveBuf& buf) const {
        const RKMath& M = rkmath();
        long L = 0;
        for (const auto& [x, mm] : _m[r]) {
            if (x == r) { L = mm.out; continue; }
            touch(x);
            _sc_out[x] = mm.out;
            _sc_in[x] = mm.in;
        }
        long nr = _wr[r], nt = _wr[t], n1 = nr + nt;
        long B0 = B();
        double dS = B_delta(B0, B0 - (nt > 0 ? 1 : 0));
        dS -= M.lgam1(n1) - M.lgam1(nr) - M.lgam1(nt);
        long ep1 = _ep[r] + _ep[t], em1 = _em[r] + _em[t];
        if (_dc) {
            dS += M.lgam1(ep1) - M.lgam1(_ep[r]) - M.lgam1(_ep[t]);
            dS += M.lgam1(em1) - M.lgam1(_em[r]) - M.lgam1(_em[t]);
            dS += deg_dl_base(n1, ep1, em1) - deg_dl_base(nr, _ep[r], _em[r]) -
                  deg_dl_base(nt, _ep[t], _em[t]);
            if (_dist) {
                auto hist = [&](const rk_hash_map<long, long>& hr, const rk_hash_map<long, long>& ht) {
                    if (ht.empty()) return;
                    for (const auto& [k, c] : hr) {
                        auto it = ht.find(k);
                        if (it == ht.end()) continue;
                        dS -= M.lgam1(c + it->second) - M.lgam1(c) - M.lgam1(it->second);
                    }
                };
                hist(_h_out[r], _h_out[t]);
                hist(_h_in[r], _h_in[t]);
            }
        } else {
            long dr = _ep[r] + _em[r], dt = _ep[t] + _em[t];
            dS += (dr + dt) * M.logn(n1) - dr * M.logn(nr) - (nt > 0 ? dt * M.logn(nt) : 0.0);
        }
        return dS + edge_delta(r, t, L, buf);
    }

    void apply_edge_delta(const MoveBuf& buf) {
        for (int i = 0; i < 4; ++i) _Es[i] += buf.dE[i];
        if (_distance) {
            for (const auto& [d, dd] : buf.ed_d) {
                if (dd.first == 0 && dd.second == 0) continue;
                auto& entry = _ed[d];
                entry.first += dd.first;
                entry.second += dd.second;
                if (entry.first == 0 && entry.second == 0) _ed.erase(d);
            }
            _Dp += buf.dDp;
            _Dm += buf.dDm;
        }
        auto add_m = [](rk_hash_map<int, MM>& mp, int key_g, long d_out, long d_in) {
            auto mit = mp.try_emplace(key_g).first;
            mit->second.out += d_out;
            mit->second.in += d_in;
            if (mit->second.out <= 0 && mit->second.in <= 0) mp.erase(mit);
        };
        for (const auto& pd : buf.pdeltas) {
            if (pd.a == pd.b) {
                add_m(_m[pd.a], pd.a, pd.dm, pd.dm);
            } else {
                add_m(_m[pd.a], pd.b, pd.dm, 0);
                add_m(_m[pd.b], pd.a, 0, pd.dm);
            }
        }
    }

    void apply_move(int v, int r, int s, const MoveBuf& buf) {
        if (_dc && _dist) {
            auto ito = _h_out[r].find(_kout[v]);
            if (ito != _h_out[r].end() && --ito->second == 0) _h_out[r].erase(ito);
            _h_out[s][_kout[v]]++;
            auto iti = _h_in[r].find(_kin[v]);
            if (iti != _h_in[r].end() && --iti->second == 0) _h_in[r].erase(iti);
            _h_in[s][_kin[v]]++;
        }
        remove_member(v, r);
        _b[v] = s;
        add_member(v, s);
        _ep[r] -= _kout[v]; _ep[s] += _kout[v];
        _em[r] -= _kin[v];  _em[s] += _kin[v];
        apply_edge_delta(buf);
    }

    void apply_merge(int r, int t, const MoveBuf& buf) {
        if (_dc && _dist) {
            for (const auto& [k, c] : _h_out[r]) _h_out[t][k] += c;
            for (const auto& [k, c] : _h_in[r]) _h_in[t][k] += c;
            _h_out[r].clear();
            _h_in[r].clear();
        }
        if (_wr[t] == 0) {
            take_empty(t);
            _occ_pos[t] = static_cast<int>(_occupied.size());
            _occupied.push_back(t);
        }
        for (int v : _members[r]) {
            _b[v] = t;
            _pos[v] = static_cast<int>(_members[t].size());
            _members[t].push_back(v);
        }
        _members[r].clear();
        _wr[t] += _wr[r];
        _wr[r] = 0;
        _ep[t] += _ep[r]; _ep[r] = 0;
        _em[t] += _em[r]; _em[r] = 0;
        int op = _occ_pos[r];
        int lo = _occupied.back();
        _occupied[op] = lo;
        _occ_pos[lo] = op;
        _occupied.pop_back();
        _occ_pos[r] = -1;
        push_empty(r);
        apply_edge_delta(buf);
    }

    void push_empty(int r) {
        _empty_pos[r] = static_cast<int>(_empty.size());
        _empty.push_back(r);
    }

    void take_empty(int s) {
        int i = _empty_pos[s];
        if (i >= 0) {
            int last = _empty.back();
            _empty[i] = last;
            _empty_pos[last] = i;
            _empty.pop_back();
            _empty_pos[s] = -1;
        }
    }

    void add_member(int v, int r) {
        if (_wr[r] == 0) {
            take_empty(r);
            _occ_pos[r] = static_cast<int>(_occupied.size());
            _occupied.push_back(r);
        }
        _pos[v] = static_cast<int>(_members[r].size());
        _members[r].push_back(v);
        _wr[r]++;
    }

    void remove_member(int v, int r) {
        int p = _pos[v];
        int last = _members[r].back();
        _members[r][p] = last;
        _pos[last] = p;
        _members[r].pop_back();
        if (--_wr[r] == 0) {
            int op = _occ_pos[r];
            int lo = _occupied.back();
            _occupied[op] = lo;
            _occ_pos[lo] = op;
            _occupied.pop_back();
            _occ_pos[r] = -1;
            push_empty(r);
        }
    }
};

// ---------------------------------------------------------------------------
// Dense undirected upper level for NestedRankedSBM (levels l >= 1)

class DenseUndirLevel {
public:
    DenseUndirLevel(int N, bool is_top)
        : _N(N), _is_top(is_top), _cap(std::max(2, N)),
          _adj(N), _b(N, 0), _wr(_cap, 0), _ep(_cap, 0),
          _occ_pos(_cap, -1), _empty_pos(_cap, -1),
          _members(_cap), _pos(N, 0), _m_out(_cap) {
        _empty.reserve(_cap);
        for (int r = _cap - 1; r >= 0; --r) push_empty(r);
    }

    void set_edges(std::vector<std::tuple<int, int, long>> edges) {
        _edges = std::move(edges);
        _E = 0;
        _adj.assign(_N, {});
        for (int ei = 0; ei < static_cast<int>(_edges.size()); ++ei) {
            auto [u, v, m] = _edges[ei];
            _E += m;
            _adj[u].push_back({v, ei});
            if (u != v) _adj[v].push_back({u, ei});
        }
        rkmath().ensure(static_cast<size_t>(_N + _E + 64));
    }

    int N() const { return _N; }
    long E() const { return _E; }
    int B() const { return static_cast<int>(_occupied.size()); }
    int group(int v) const { return _b[v]; }
    int size(int r) const { return _wr[r]; }
    const std::vector<int>& occupied() const { return _occupied; }
    const std::vector<int>& members(int r) const { return _members[r]; }
    const std::vector<int>& blocks() const { return _b; }
    int empty_group() const { return _empty.empty() ? -1 : _empty.back(); }
    int random_occupied(RKRng& rng) const { return _occupied[rng.index(_occupied.size())]; }

    void set_partition(const std::vector<int>& b) {
        for (int r : _occupied) {
            _wr[r] = 0;
            _ep[r] = 0;
            _members[r].clear();
            _occ_pos[r] = -1;
            _m_out[r].clear();
        }
        _occupied.clear();
        _empty.clear();
        _empty_pos.assign(_cap, -1);
        for (int r = _cap - 1; r >= 0; --r) push_empty(r);
        _pairs.clear();
        for (int v = 0; v < _N; ++v) {
            _b[v] = b[v];
            add_member(v, b[v]);
        }
        for (const auto& [u, v, m] : _edges) {
            int r = _b[u], s = _b[v];
            _pairs[rk_undir_pack(r, s)] += m;
            _ep[r] += m;
            _ep[s] += m;
            if (r == s) _m_out[r][r] += 2 * m;
            else { _m_out[r][s] += m; _m_out[s][r] += m; }
        }
    }

    double entropy() const {
        const RKMath& M = rkmath();
        long Bn = B();
        double S = 0.0;
        if (_N > 0) {
            S += M.logn(_N) + M.lbinom(_N - 1, Bn - 1) + M.lgam1(_N);
            for (int r : _occupied) S -= M.lgam1(_wr[r]);
        }
        if (_is_top && _E > 0) {
            int64_t P = int64_t(Bn) * (Bn + 1) / 2;
            S += M.lbinom(P + _E - 1, _E);
        }
        for (const auto& [pk, m] : _pairs) {
            if (m <= 0) continue;
            auto [r, s] = rk_unpack(pk);
            int64_t nn = (r == s) ? (int64_t(_wr[r]) * (_wr[r] + 1) / 2)
                                  : (int64_t(_wr[r]) * _wr[s]);
            S += M.lbinom(nn + m - 1, m);
        }
        return S;
    }

    double move(int v, int s) {
        int r = _b[v];
        if (r == s) return 0.0;
        double s0 = entropy();
        // Simple exact update (upper levels are small!)
        for (const auto& [nbr, ei] : _adj[v]) {
            auto [eu, ev, m] = _edges[ei];
            if (eu == ev) {
                add_pair(r, r, -m);
                add_pair(s, s, +m);
                _ep[r] -= 2 * m;
                _ep[s] += 2 * m;
            } else {
                int t = _b[nbr];
                add_pair(r, t, -m);
                add_pair(s, t, +m);
                _ep[r] -= m;
                _ep[s] += m;
            }
        }
        remove_member(v, r);
        _b[v] = s;
        add_member(v, s);
        return entropy() - s0;
    }

    double virtual_move(int v, int s) {
        int r = _b[v];
        if (r == s) return 0.0;
        double dS = move(v, s);
        move(v, r);
        return dS;
    }

    void apply_last_virtual_move(int v, int s) { move(v, s); }

    double merge(int r, int t) {
        if (r == t || _wr[r] == 0) return 0.0;
        std::vector<int> verts = _members[r];
        double dS = 0.0;
        for (int v : verts) dS += move(v, t);
        return dS;
    }

    double virtual_merge(int r, int t) {
        if (r == t || _wr[r] == 0) return 0.0;
        std::vector<int> verts = _members[r];
        double dS = 0.0;
        for (int v : verts) dS += move(v, t);
        for (int v : verts) move(v, r);
        return dS;
    }

    int sample_group(int v, double c, RKRng& rng) const {
        if (_occupied.empty()) return 0;
        if (_adj[v].empty() || std::isinf(c))
            return _occupied[rng.index(_occupied.size())];
        int nbr = _adj[v][rng.index(_adj[v].size())].first;
        int t = _b[nbr];
        long kt = _ep[t];
        double B_act = static_cast<double>(_occupied.size());
        if (rng.unif() < (c * B_act) / (static_cast<double>(kt) + c * B_act))
            return _occupied[rng.index(_occupied.size())];
        double u = rng.unif() * static_cast<double>(kt);
        double acc = 0.0;
        for (const auto& [s, m] : _m_out[t]) {
            acc += static_cast<double>(m);
            if (u <= acc) return s;
        }
        return _occupied[rng.index(_occupied.size())];
    }

    double move_prob(int v, int s, double c) const {
        if (_occupied.empty()) return 0.0;
        double B_act = static_cast<double>(_occupied.size());
        if (_adj[v].empty() || std::isinf(c)) return 1.0 / B_act;
        double prob = 0.0;
        for (const auto& [nbr, ei] : _adj[v]) {
            (void)ei;
            int t = _b[nbr];
            long kt = _ep[t];
            auto it = _m_out[t].find(s);
            long m_ts = (it == _m_out[t].end()) ? 0 : it->second;
            prob += (static_cast<double>(m_ts) + c) / (static_cast<double>(kt) + c * B_act);
        }
        return prob / static_cast<double>(_adj[v].size());
    }

    int coarsen_undirected(std::vector<std::tuple<int, int, long>>& out_edges) const {
        std::vector<int> occ = _occupied;
        std::sort(occ.begin(), occ.end());
        rk_hash_map<int, int> gmap;
        for (size_t i = 0; i < occ.size(); ++i) gmap.emplace(occ[i], static_cast<int>(i));
        out_edges.clear();
        for (const auto& [pk, m] : _pairs) {
            if (m <= 0) continue;
            auto [r, s] = rk_unpack(pk);
            out_edges.emplace_back(gmap[r], gmap[s], m);
        }
        return static_cast<int>(occ.size());
    }

    Rcpp::IntegerVector external_blocks_r() const {
        std::vector<int> occ = _occupied;
        std::sort(occ.begin(), occ.end());
        rk_hash_map<int, int> gmap;
        for (size_t i = 0; i < occ.size(); ++i) gmap.emplace(occ[i], static_cast<int>(i) + 1);
        Rcpp::IntegerVector out(_N);
        for (int v = 0; v < _N; ++v) out[v] = gmap[_b[v]];
        return out;
    }

private:
    int _N;
    bool _is_top;
    int _cap;
    long _E = 0;
    std::vector<std::tuple<int, int, long>> _edges;
    std::vector<std::vector<std::pair<int, int>>> _adj;
    std::vector<int> _b, _wr;
    std::vector<long> _ep;
    std::vector<int> _occ_pos, _occupied, _empty, _empty_pos;
    std::vector<std::vector<int>> _members;
    std::vector<int> _pos;
    rk_hash_map<uint64_t, long> _pairs;
    std::vector<rk_hash_map<int, long>> _m_out;

    void add_pair(int a, int b_g, long dm) {
        uint64_t pk = rk_undir_pack(a, b_g);
        auto it = _pairs.find(pk);
        if (it == _pairs.end()) {
            if (dm > 0) _pairs.emplace(pk, dm);
        } else {
            it->second += dm;
            if (it->second <= 0) _pairs.erase(it);
        }
        auto add_m = [](rk_hash_map<int, long>& mp, int k, long d) {
            auto mit = mp.find(k);
            if (mit == mp.end()) { if (d > 0) mp.emplace(k, d); }
            else { mit->second += d; if (mit->second <= 0) mp.erase(mit); }
        };
        if (a == b_g) add_m(_m_out[a], a, 2 * dm);
        else { add_m(_m_out[a], b_g, dm); add_m(_m_out[b_g], a, dm); }
    }

    void push_empty(int r) {
        _empty_pos[r] = static_cast<int>(_empty.size());
        _empty.push_back(r);
    }

    void take_empty(int s) {
        int i = _empty_pos[s];
        if (i >= 0) {
            int last = _empty.back();
            _empty[i] = last;
            _empty_pos[last] = i;
            _empty.pop_back();
            _empty_pos[s] = -1;
        }
    }

    void add_member(int v, int r) {
        if (_wr[r] == 0) {
            take_empty(r);
            _occ_pos[r] = static_cast<int>(_occupied.size());
            _occupied.push_back(r);
        }
        _pos[v] = static_cast<int>(_members[r].size());
        _members[r].push_back(v);
        _wr[r]++;
    }

    void remove_member(int v, int r) {
        int p = _pos[v];
        int last = _members[r].back();
        _members[r][p] = last;
        _pos[last] = p;
        _members[r].pop_back();
        if (--_wr[r] == 0) {
            int op = _occ_pos[r];
            int lo = _occupied.back();
            _occupied[op] = lo;
            _occ_pos[lo] = op;
            _occupied.pop_back();
            _occ_pos[r] = -1;
            push_empty(r);
        }
    }
};

// ---------------------------------------------------------------------------
// Rank optimization & label MCMC sweeps on RankedState

inline std::vector<int> rk_groups_by_rank(const RankedState& s) {
    std::vector<int> occ = s.occupied();
    std::sort(occ.begin(), occ.end(), [&](int x, int y) {
        return s.rank_of(x) != s.rank_of(y) ? s.rank_of(x) < s.rank_of(y) : x < y;
    });
    return occ;
}

// Without distances only the order and the ties of the ranks enter the
// description length, and the search may keep them at any values.
inline bool rk_free_ranks(const RankedState& st) {
    return !st.distance() && (st.unique() || st.M() >= static_cast<long>(st.N()));
}

// New ranks in the same order: the k-th distinct rank becomes
// offset + k * gap. Does not change the description length without
// distances; with them it may.
inline void rk_respace_ranks(RankedState& st, long gap, long offset = 0) {
    std::vector<int> occ = rk_groups_by_rank(st);
    std::vector<long> nu(occ.size());
    long k = -1, prev = 0;
    for (size_t i = 0; i < occ.size(); ++i) {
        long u = st.rank_of(occ[i]);
        if (i == 0 || u != prev) ++k;
        prev = u;
        nu[i] = offset + k * gap;
    }
    st.assign_ranks_same_order(occ, nu);
}

const long RK_GAP = 1L << 20;

// One pass over the groups (ranks free): each takes the best place in the
// order given the others, among a tie with a neighbouring group or a place
// between two of them. A group is placed in O(d log d) for d neighbouring
// groups, from running sums over the neighbours in rank order.
bool rk_order_pass(RankedState& st, RKRng& rng) {
    std::vector<int> occ = st.occupied();
    if (occ.size() <= 1) return false;
    rk_respace_ranks(st, RK_GAP, RK_GAP);
    const bool uniq = st.unique();
    rk_hash_set<long> used;
    if (uniq) for (int g : occ) used.insert(st.rank_of(g));
    rng.shuffle(occ);
    struct NU { long u, out, in; };
    std::vector<NU> nb;
    bool improved = false;
    for (int r : occ) {
        const auto& nbrs = st.neighbours(r);
        if (nbrs.empty()) continue;
        nb.clear();
        for (const auto& x : nbrs) nb.push_back({st.rank_of(x.t), x.out, x.in});
        std::sort(nb.begin(), nb.end(), [](const NU& a, const NU& b) { return a.u < b.u; });
        long ur = st.rank_of(r);
        const auto& Es = st.Es();
        long b0 = Es[0], b1 = Es[1], b2 = Es[2];
        long tot_out = 0, tot_in = 0;
        for (const auto& x : nb) {
            tot_out += x.out;
            tot_in += x.in;
            if (ur < x.u) { b0 -= x.out; b2 -= x.in; }
            else if (ur > x.u) { b2 -= x.out; b0 -= x.in; }
            else b1 -= x.out + x.in;
        }
        auto score = [&](long up, long down, long lat) {
            return rk_Sd(b0 + up, b2 + down) + static_cast<double>(b1 + lat) * RK_LOG2;
        };
        double cur = rk_Sd(Es[0], Es[2]) + static_cast<double>(Es[1]) * RK_LOG2;
        double best = cur - 1e-9;
        long best_u = ur;
        bool found = false;
        auto consider_gap = [&](bool has_lo, long lo, bool has_hi, long hi,
                                long below_out, long below_in) {
            if ((!has_lo || ur > lo) && (!has_hi || ur < hi)) return;  // where it is
            double sc = score(tot_out - below_out + below_in, below_out + tot_in - below_in, 0);
            if (sc >= best) return;
            long val;
            if (!has_lo) val = hi - RK_GAP;
            else if (!has_hi) val = lo + RK_GAP;
            else {
                if (hi - lo < 2) return;
                val = lo + (hi - lo) / 2;
            }
            if (uniq && used.count(val)) {
                bool ok = false;
                for (long k = 1; k <= 64 && !ok; ++k) {
                    long a = val + k, b = val - k;
                    if ((!has_hi || a < hi) && !used.count(a)) { val = a; ok = true; }
                    else if ((!has_lo || b > lo) && !used.count(b)) { val = b; ok = true; }
                }
                if (!ok) return;
            }
            best = sc;
            best_u = val;
            found = true;
        };
        long below_out = 0, below_in = 0;
        bool has_lo = false;
        long lo = 0;
        size_t i = 0;
        while (i < nb.size()) {
            long w = nb[i].u;
            long at_out = 0, at_in = 0;
            size_t j = i;
            for (; j < nb.size() && nb[j].u == w; ++j) { at_out += nb[j].out; at_in += nb[j].in; }
            consider_gap(has_lo, lo, true, w, below_out, below_in);
            if (!uniq && w != ur) {
                double sc = score(tot_out - below_out - at_out + below_in,
                                  below_out + tot_in - below_in - at_in, at_out + at_in);
                if (sc < best) { best = sc; best_u = w; found = true; }
            }
            below_out += at_out;
            below_in += at_in;
            has_lo = true;
            lo = w;
            i = j;
        }
        consider_gap(true, lo, false, 0, below_out, below_in);
        if (found && best_u != ur) {
            if (uniq) { used.erase(ur); used.insert(best_u); }
            st.relabel_group(r, best_u);
            improved = true;
        }
    }
    return improved;
}

// Unique ranks: make them 0, ..., B - 1 in the same order.
inline void rk_pack_ranks(RankedState& st) {
    std::vector<int> occ = rk_groups_by_rank(st);
    std::vector<long> nu(occ.size());
    bool same = true;
    for (size_t i = 0; i < occ.size(); ++i) {
        nu[i] = static_cast<long>(i);
        if (st.rank_of(occ[i]) != nu[i]) same = false;
    }
    if (!same) st.assign_ranks_same_order(occ, nu);
}

void ranked_optimize_u_generic(RankedState& st, RKRng& rng, int max_passes) {
    std::vector<int> occ = st.occupied();
    if (occ.size() <= 1) return;
    const bool small = occ.size() <= 30;

    std::vector<long> cand_u;
    for (int pass = 0; pass < max_passes; ++pass) {
        bool improved = false;
        rng.shuffle(occ);
        for (size_t i = 0; i < occ.size(); ++i) {
            int r = occ[i];
            if (!st.unique()) {
                // Candidate ranks: with few groups the ranks in use and
                // their neighbours; with many, those of two groups next to r
                cand_u.clear();
                auto add = [&](long u) {
                    cand_u.push_back(u);
                    if (u > 0) cand_u.push_back(u - 1);
                    if (u + 1 < st.M()) cand_u.push_back(u + 1);
                };
                if (small) {
                    for (int g : occ) add(st.rank_of(g));
                } else {
                    add(st.rank_of(r));
                    const auto& nb = st.neighbours(r);
                    for (int k = 0; k < 2 && !nb.empty(); ++k)
                        add(st.rank_of(nb[rng.index(nb.size())].t));
                }
                std::sort(cand_u.begin(), cand_u.end());
                cand_u.erase(std::unique(cand_u.begin(), cand_u.end()), cand_u.end());
                long best_u = st.rank_of(r);
                double best_dS = -1e-11;
                for (long nu : cand_u) {
                    if (nu == st.rank_of(r) || nu < 0 || nu >= st.M()) continue;
                    double dS = st.relabel_group_dS(r, nu);
                    if (dS < best_dS) {
                        best_dS = dS;
                        best_u = nu;
                    }
                }
                if (best_u != st.rank_of(r)) {
                    st.relabel_group(r, best_u);
                    improved = true;
                }
            }
            // Also try swapping rank with another occupied group
            if (small) {
                int best_s = -1;
                double best_dS = -1e-11;
                for (size_t j = 0; j < occ.size(); ++j) {
                    if (occ[j] == r) continue;
                    double dS = st.swap_group_ranks_dS(r, occ[j]);
                    if (dS < best_dS) {
                        best_dS = dS;
                        best_s = occ[j];
                    }
                }
                if (best_s >= 0) {
                    st.swap_group_ranks(r, best_s);
                    improved = true;
                }
            } else {
                for (int k = 0; k < 2; ++k) {
                    int s = occ[rng.index(occ.size())];
                    if (s == r) continue;
                    double dS = st.swap_group_ranks_dS(r, s);
                    if (dS < -1e-11) {
                        st.swap_group_ranks(r, s);
                        improved = true;
                    }
                }
            }
        }
        if (!improved) break;
    }
}

void ranked_optimize_u(RankedState& st, RKRng& rng, int max_passes = 8) {
    if (st.B() <= 1) return;
    if (rk_free_ranks(st)) {
        for (int pass = 0; pass < max_passes; ++pass)
            if (!rk_order_pass(st, rng)) break;
        // back to 0, ..., K - 1, where the samplers expect them
        rk_respace_ranks(st, 1, 0);
    } else {
        ranked_optimize_u_generic(st, rng, max_passes);
    }
    // Canonicalize orientation so upstream >= downstream (pure symmetry when distance=FALSE)
    if (!st.distance() && st.Es()[2] > st.Es()[0]) {
        std::vector<int> occ = st.occupied();
        long max_u = 0;
        for (int g : occ) max_u = std::max(max_u, st.rank_of(g));
        // Reflect all ranks: u' = max_u - u (exact symmetry: swaps E[0] and E[2]!)
        std::vector<long> new_u(occ.size());
        for (size_t i = 0; i < occ.size(); ++i) new_u[i] = max_u - st.rank_of(occ[i]);
        // Apply via temporary negative offset to avoid collisions if needed
        for (size_t i = 0; i < occ.size(); ++i) st.relabel_group(occ[i], -1000000 - static_cast<long>(i));
        for (size_t i = 0; i < occ.size(); ++i) st.relabel_group(occ[i], new_u[i]);
    }
}

// The rank a group opened next will have, where the greedy sweeps open
// one: with unique ranks it must differ from those in use.
inline void rk_prepare_empty(RankedState& s, int t) {
    if (t < 0 || !s.unique()) return;
    long mx = -1;
    for (int g : s.occupied()) mx = std::max(mx, s.rank_of(g));
    s.set_empty_rank(t, mx + 1);
}

void ranked_label_mcmc_sweep(RankedState& st, RKRng& rng, double beta,
                             double& total_dS, size_t& nattempts, size_t& nmoves) {
    std::vector<int> occ = st.occupied();
    // A single group has no other to swap ranks with, but if ranks may
    // repeat its own rank still moves over the M values.
    if (occ.empty() || (occ.size() == 1 && (st.unique() || st.M() <= 1))) return;
    rng.shuffle(occ);

    for (int r : occ) {
        ++nattempts;
        if (st.unique()) {
            // Symmetric swap proposal between r and another occupied group s
            int s = occ[rng.index(occ.size())];
            if (s == r) continue;
            double dS = st.swap_group_ranks_dS(r, s);
            bool accept = std::isinf(beta)
                              ? (dS < 0.0)
                              : (dS <= 0.0 || rng.unif() < std::exp(-beta * dS));
            if (accept) {
                st.swap_group_ranks(r, s);
                total_dS += dS;
                ++nmoves;
            }
        } else {
            // Symmetric proposal over {0, ..., M - 1} or swap with another group
            if (rng.unif() < 0.5) {
                int s = occ[rng.index(occ.size())];
                if (s == r) continue;
                double dS = st.swap_group_ranks_dS(r, s);
                bool accept = std::isinf(beta)
                                  ? (dS < 0.0)
                                  : (dS <= 0.0 || rng.unif() < std::exp(-beta * dS));
                if (accept) {
                    st.swap_group_ranks(r, s);
                    total_dS += dS;
                    ++nmoves;
                }
            } else {
                // Uniformly pick among {0, ..., M-1} (symmetric proposal -> Hastings ratio = 1!)
                long nu = static_cast<long>(rng.index(static_cast<size_t>(st.M())));
                if (nu == st.rank_of(r)) continue;
                double dS = st.relabel_group_dS(r, nu);
                bool accept = std::isinf(beta)
                                  ? (dS < 0.0)
                                  : (dS <= 0.0 || rng.unif() < std::exp(-beta * dS));
                if (accept) {
                    st.relabel_group(r, nu);
                    total_dS += dS;
                    ++nmoves;
                }
            }
        }
    }
}

void ranked_greedy_sweeps(RankedState& st, RKRng& rng, size_t B_min, size_t B_max,
                          int max_sweeps, double epsilon) {
    if (st.N() <= 1) return;
    std::vector<int> vs(st.N());
    std::iota(vs.begin(), vs.end(), 0);
    for (int sw = 0; sw < max_sweeps; ++sw) {
        double tot_dS = 0.0;
        rng.shuffle(vs);
        for (int v : vs) {
            int r = st.group(v);
            size_t B_cur = static_cast<size_t>(st.B());
            double best_dS = -1e-11;
            int best_s = r;
            rk_hash_set<int> cands;
            const auto& occ = st.occupied();
            if (occ.size() <= 14) {
                for (int g : occ) cands.insert(g);
            } else {
                for (int k = 0; k < 8; ++k) cands.insert(st.sample_group(v, 0.5, rng));
                for (int k = 0; k < 4; ++k) cands.insert(st.random_occupied(rng));
            }
            if (B_cur < B_max && B_cur < static_cast<size_t>(st.N()) &&
                st.size(r) > 1 && st.empty_group() >= 0) {
                rk_prepare_empty(st, st.empty_group());
                cands.insert(st.empty_group());
            }
            cands.erase(r);
            for (int s : cands) {
                if (st.size(r) == 1 && st.size(s) > 0 && B_cur <= B_min) continue;
                double dS = st.virtual_move(v, s);
                if (dS < best_dS) { best_dS = dS; best_s = s; }
            }
            if (best_s != r) tot_dS += st.move(v, best_s);
        }
        if (sw % 2 == 0) ranked_optimize_u(st, rng, 3);
        if (std::abs(tot_dS) <= epsilon) break;
    }
}

// ---------------------------------------------------------------------------
// Flat ranked MCMC at finite beta.
//
// The state is the partition together with the rank of every group, and the
// target is exp(-beta * S) over such states. A move that creates a group must
// therefore propose its rank, and that probability enters the acceptance:
//  - if ranks may repeat, the rank is drawn uniformly from the M ranks;
//  - if ranks are unique only their order matters (and with distances they
//    are 0, ..., B - 1), so the ranks are kept at 0, ..., B - 1, the new group
//    is inserted at one of the B + 1 places of the order, chosen uniformly,
//    and a group that empties leaves the order. The ranks that shift are part
//    of the move and of its description length change.
//
// Merges and splits follow graph-tool's MergeSplit: a split places the
// vertices at random, runs Gibbs sweeps between the two groups (the first
// half at beta = 1) to get a launch state that depends only on the set of
// vertices, and proposes with one more Gibbs sweep whose probability is the
// proposal probability. A merge replays that sweep from a fresh launch state
// to get the probability of the reverse split.

const int RK_MS_GIBBS = 4;  // Gibbs sweeps of a split, the last one the proposal

inline double rk_lse(double a, double b) {
    if (a == -RK_INF) return b;
    if (b == -RK_INF) return a;
    double m = std::max(a, b);
    return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// Unique ranks: make them 0, ..., B - 1 in the same order.
inline double rk_compact_ranks(RankedState& s) {
    std::vector<int> occ = rk_groups_by_rank(s);
    bool compact = true;
    for (size_t i = 0; i < occ.size(); ++i)
        if (s.rank_of(occ[i]) != static_cast<long>(i)) { compact = false; break; }
    if (compact) return 0.0;
    double dS = 0.0;
    for (size_t i = 0; i < occ.size(); ++i)
        dS += s.relabel_group(occ[i], -1000000 - static_cast<long>(i));
    for (size_t i = 0; i < occ.size(); ++i)
        dS += s.relabel_group(occ[i], static_cast<long>(i));
    return dS;
}

// Unique compact ranks: open place k of the order for the empty group t.
inline double rk_insert_rank(RankedState& s, int t, long k) {
    std::vector<int> occ = rk_groups_by_rank(s);
    double dS = 0.0;
    for (size_t i = occ.size(); i-- > 0;) {
        long u = s.rank_of(occ[i]);
        if (u < k) break;
        dS += s.relabel_group(occ[i], u + 1);
    }
    s.set_empty_rank(t, k);
    return dS;
}

// Unique ranks: close place k of the order, left by a group that emptied.
inline double rk_close_rank(RankedState& s, long k) {
    std::vector<int> occ = rk_groups_by_rank(s);
    double dS = 0.0;
    for (int g : occ) {
        long u = s.rank_of(g);
        if (u > k) dS += s.relabel_group(g, u - 1);
    }
    return dS;
}

// With distance = TRUE and unique = TRUE the rank of a group is its label
// (set_partition() enforces it): relabel the groups in rank order, so that
// the order survives the next set_partition().
inline void rk_labels_to_ranks(RankedState& s) {
    auto [eb, eu] = s.external_blocks_and_u();
    size_t B = eu.size();
    std::vector<int> by_rank(B);
    std::iota(by_rank.begin(), by_rank.end(), 0);
    std::stable_sort(by_rank.begin(), by_rank.end(),
                     [&](int x, int y) { return eu[x] < eu[y]; });
    bool same = true;
    for (size_t i = 0; i < B; ++i)
        if (by_rank[i] != static_cast<int>(i) || eu[i] != static_cast<double>(i)) { same = false; break; }
    if (same) return;
    std::vector<int> perm(B);
    for (size_t i = 0; i < B; ++i) perm[by_rank[i]] = static_cast<int>(i);
    std::vector<int> b(eb.size());
    for (int v = 0; v < eb.size(); ++v) b[v] = perm[eb[v] - 1];
    std::vector<long> u(B);
    std::iota(u.begin(), u.end(), 0L);
    s.set_partition(b, &u);
}

// One Gibbs step of v between r and t. With target < 0 the group is sampled,
// otherwise v is put in group `target`. Returns the log probability of the
// outcome; a vertex alone in its group stays.
inline double rk_ms_gibbs(RankedState& s, int v, int r, int t, double beta,
                          int target, RKRng& rng, double& acc) {
    int cur = s.group(v);
    int oth = (cur == r) ? t : r;
    if (s.size(cur) <= 1) return (target == oth) ? -RK_INF : 0.0;
    double dS = s.virtual_move(v, oth);
    double x = -beta * dS;  // log odds of the other group
    double lp_oth = (x > 0) ? -std::log1p(std::exp(-x)) : x - std::log1p(std::exp(x));
    double lp_cur = (x > 0) ? -x - std::log1p(std::exp(-x)) : -std::log1p(std::exp(x));
    bool go = (target < 0) ? (rng.unif() < std::exp(lp_oth)) : (target == oth);
    if (go) {
        if (!std::isfinite(dS)) return -RK_INF;
        s.apply_last_virtual_move(v, oth);
        acc += dS;
        return lp_oth;
    }
    return lp_cur;
}

// Put the vertices with `in_t` set in t and the others in r.
inline void rk_ms_set(RankedState& s, const std::vector<int>& vs,
                      const std::vector<char>& in_t, int r, int t, double& acc) {
    for (int v : vs) if (s.group(v) != r) acc += s.move(v, r);
    for (size_t i = 0; i < vs.size(); ++i) if (in_t[i]) acc += s.move(vs[i], t);
}

// Launch state of a split of vs (all in r, at least two) into r and the empty
// group t. Shuffles vs, which fixes the order of the sweeps.
inline void rk_ms_launch(RankedState& s, std::vector<int>& vs, int r, int t,
                         double beta, std::vector<char>& launch, RKRng& rng,
                         double& acc) {
    rng.shuffle(vs);
    acc += s.move(vs[1], t);
    for (size_t i = 2; i < vs.size(); ++i)
        if (rng.unif() < 0.5) acc += s.move(vs[i], t);
    for (int sw = 1; sw < RK_MS_GIBBS; ++sw) {
        double bsw = (sw <= (RK_MS_GIBBS - 1) / 2) ? 1.0 : beta;
        for (int v : vs) rk_ms_gibbs(s, v, r, t, bsw, -1, rng, acc);
    }
    launch.resize(vs.size());
    for (size_t i = 0; i < vs.size(); ++i) launch[i] = (s.group(vs[i]) == t);
}

// Log probability that the last sweep, from the launch state, gives the
// division `target` (its swap, with flip).
inline double rk_ms_scan_prob(RankedState& s, const std::vector<int>& vs,
                              const std::vector<char>& launch,
                              const std::vector<char>& target, bool flip,
                              int r, int t, double beta, RKRng& rng, double& acc) {
    rk_ms_set(s, vs, launch, r, t, acc);
    double lp = 0.0;
    for (size_t i = 0; i < vs.size(); ++i) {
        bool to_t = flip ? !target[i] : target[i];
        lp += rk_ms_gibbs(s, vs[i], r, t, beta, to_t ? t : r, rng, acc);
        if (lp == -RK_INF) break;
    }
    return lp;
}

void ranked_flat_exact_sweep(RankedState& s, RKRng& rng, double beta, double c,
                             double d, bool multiflip, size_t B_min, size_t B_max,
                             double& total_dS, size_t& nattempts, size_t& nmoves) {
    const bool uniq = s.unique();
    const double M = static_cast<double>(s.M());
    const size_t N = static_cast<size_t>(s.N());
    if (uniq) total_dS += rk_compact_ranks(s);

    auto accept_move = [&](double dS, double log_q_ratio) {
        if (std::isnan(dS) || std::isnan(log_q_ratio)) return false;
        double log_a = -beta * dS + log_q_ratio;
        return log_a >= 0.0 || std::log(rng.unif()) < log_a;
    };
    // log probability of the rank given to a new group among B groups
    auto log_rank_prob = [&](size_t B) {
        return uniq ? -std::log(static_cast<double>(B) + 1.0) : -std::log(M);
    };
    auto can_create = [&](size_t B) {
        return B < N && B < B_max && d > 0.0 && s.empty_group() >= 0;
    };
    // gives the empty group t its rank; returns the description length change
    auto draw_rank = [&](int t, size_t B) {
        if (uniq) return rk_insert_rank(s, t, static_cast<long>(rng.index(B + 1)));
        s.set_empty_rank(t, static_cast<long>(rng.index(static_cast<size_t>(s.M()))));
        return 0.0;
    };

    // 1. Single-vertex moves
    std::vector<int> vs(s.N());
    std::iota(vs.begin(), vs.end(), 0);
    rng.shuffle(vs);
    for (int v : vs) {
        ++nattempts;
        int r = s.group(v);
        size_t B = static_cast<size_t>(s.B());
        double p_new = can_create(B) ? std::min(d, 1.0) : 0.0;
        if (p_new > 0.0 && rng.unif() < p_new) {
            // v opens a new group
            if (s.size(r) == 1) continue;
            int t = s.empty_group();
            double dS = draw_rank(t, B);
            long k = s.rank_of(t);
            dS += s.move(v, t);
            // reverse: v, alone in t, moves back to r and t empties
            double p_new_rev = can_create(B + 1) ? std::min(d, 1.0) : 0.0;
            double prev = (1.0 - p_new_rev) * s.move_prob(v, r, c);
            bool ok = (B + 1 > B_min) && prev > 0.0 &&
                accept_move(dS, std::log(prev) - std::log(p_new) - log_rank_prob(B));
            if (ok) { total_dS += dS; ++nmoves; }
            else {
                s.move(v, r);
                if (uniq) rk_close_rank(s, k);
            }
            continue;
        }
        int t = s.sample_group(v, c, rng);
        if (t == r || s.size(t) == 0) continue;
        bool empties = (s.size(r) == 1);
        if (empties && B <= B_min) continue;
        double pfwd = (1.0 - p_new) * s.move_prob(v, t, c);
        if (pfwd <= 0.0) continue;
        long k = s.rank_of(r);
        double dS = s.move(v, t);
        double prev;
        if (empties) {
            if (uniq) dS += rk_close_rank(s, k);
            // reverse: v opens a new group with the rank r had
            double p_new_rev = can_create(B - 1) ? std::min(d, 1.0) : 0.0;
            prev = p_new_rev * std::exp(log_rank_prob(B - 1));
        } else {
            prev = (1.0 - p_new) * s.move_prob(v, r, c);
        }
        if (prev > 0.0 && accept_move(dS, std::log(prev) - std::log(pfwd))) {
            total_dS += dS;
            ++nmoves;
        } else {
            if (empties) {
                if (uniq) rk_insert_rank(s, r, k);
                else s.set_empty_rank(r, k);
            }
            s.move(v, r);
        }
    }

    // 2. Ranks of the groups
    ranked_label_mcmc_sweep(s, rng, beta, total_dS, nattempts, nmoves);

    // 3. Merges and splits: a number of attempts that does not depend on the
    //    state, each a split or a merge with equal probability
    if (!multiflip) return;
    size_t n_ms = std::max<size_t>(1, static_cast<size_t>(std::ceil(std::sqrt(static_cast<double>(N)))));
    for (size_t step = 0; step < n_ms; ++step) {
        ++nattempts;
        size_t B = static_cast<size_t>(s.B());
        if (rng.unif() < 0.5) {
            // split r into r and a new group t
            if (B >= B_max || B >= N || s.empty_group() < 0) continue;
            int r = s.random_occupied(rng);
            if (s.size(r) < 2) continue;
            std::vector<int> mem = s.members(r);
            int t = s.empty_group();
            double dS = draw_rank(t, B);
            long k = s.rank_of(t);
            bool same_rank = (!uniq && k == s.rank_of(r));
            std::vector<char> launch, prop(mem.size());
            rk_ms_launch(s, mem, r, t, beta, launch, rng, dS);
            double lp = 0.0;
            for (size_t i = 0; i < mem.size(); ++i) {
                lp += rk_ms_gibbs(s, mem[i], r, t, beta, -1, rng, dS);
                prop[i] = (s.group(mem[i]) == t);
            }
            double dS_prop = dS;
            if (same_rank) {
                // the swapped division is the same state
                lp = rk_lse(lp, rk_ms_scan_prob(s, mem, launch, prop, true, r, t, beta, rng, dS));
                rk_ms_set(s, mem, prop, r, t, dS);
            }
            double log_fwd = -std::log(static_cast<double>(B)) + log_rank_prob(B) + lp;
            // reverse: the merge draws both groups uniformly, so a pair in a
            // given order has probability 1 / (B + 1)^2; either order gives
            // this state if the two groups have the same rank
            double log_rev = -2.0 * std::log(static_cast<double>(B + 1)) +
                             (same_rank ? RK_LOG2 : 0.0);
            if (accept_move(dS_prop, log_rev - log_fwd)) {
                total_dS += dS_prop;
                ++nmoves;
            } else {
                for (int v : mem) if (s.group(v) != r) s.move(v, r);
                if (uniq) rk_close_rank(s, k);
            }
        } else {
            // merge: group a dissolves into group b, which keeps its rank
            if (B < 2 || B <= B_min) continue;
            int a = s.random_occupied(rng);
            int b = s.random_occupied(rng);
            if (a == b) continue;
            std::vector<int> mem = s.members(a);
            std::vector<int> first = mem;
            for (int v : s.members(b)) mem.push_back(v);
            long k = s.rank_of(a);
            bool same_rank = (!uniq && k == s.rank_of(b));
            double dS = 0.0;
            for (int v : first) dS += s.move(v, b);
            if (uniq) dS += rk_close_rank(s, k);
            double dS_merge = dS;
            // reverse split: b is chosen, the new group gets the rank of a,
            // and the last sweep gives back the two groups
            if (uniq) dS += rk_insert_rank(s, a, k);
            else s.set_empty_rank(a, k);
            std::vector<char> launch, orig(mem.size());
            rk_ms_launch(s, mem, b, a, beta, launch, rng, dS);
            rk_hash_set<int> in_a(first.begin(), first.end());
            for (size_t i = 0; i < mem.size(); ++i) orig[i] = in_a.count(mem[i]) > 0;
            double lp = rk_ms_scan_prob(s, mem, launch, orig, false, b, a, beta, rng, dS);
            if (same_rank)
                lp = rk_lse(lp, rk_ms_scan_prob(s, mem, launch, orig, true, b, a, beta, rng, dS));
            double log_rev = -std::log(static_cast<double>(B - 1)) + log_rank_prob(B - 1) + lp;
            // a uniform, b uniform: a pair in a given order has probability
            // 1 / B^2 (a == b is a rejected attempt)
            double log_fwd = -2.0 * std::log(static_cast<double>(B)) + (same_rank ? RK_LOG2 : 0.0);
            if (accept_move(dS_merge, log_rev - log_fwd)) {
                for (int v : mem) if (s.group(v) != b) s.move(v, b);
                if (uniq) rk_close_rank(s, k);
                total_dS += dS_merge;
                ++nmoves;
            } else {
                double tmp = 0.0;
                rk_ms_set(s, mem, orig, b, a, tmp);
            }
        }
    }
}

void ranked_flat_mcmc_sweep(RankedState& s, RKRng& rng, double beta, double c,
                            double d, bool multiflip, size_t B_min, size_t B_max,
                            double& total_dS, size_t& nattempts, size_t& nmoves) {
    if (s.N() <= 1 || s.E() == 0) return;
    if (!std::isinf(beta)) {
        ranked_flat_exact_sweep(s, rng, beta, c, d, multiflip, B_min, B_max,
                                total_dS, nattempts, nmoves);
        if (s.distance() && s.unique()) rk_labels_to_ranks(s);
        return;
    }
    // beta = Inf: greedy moves, used by the minimizer
    std::vector<int> vs(s.N());
    std::iota(vs.begin(), vs.end(), 0);
    rng.shuffle(vs);

    // 1. Single-node vertex moves
    for (int v : vs) {
        ++nattempts;
        int r = s.group(v);
        size_t B_cur = static_cast<size_t>(s.B());
        bool can_create = (B_cur < static_cast<size_t>(s.N()) &&
                           B_cur < B_max && d > 0.0 && s.empty_group() >= 0);
        double p_new = can_create ? d : 0.0;
        bool propose_new = (can_create && rng.unif() < p_new);
        int t;
        double pfwd = 0.0;
        if (propose_new) {
            if (s.size(r) == 1) continue;
            t = s.empty_group();
            rk_prepare_empty(s, t);
            pfwd = p_new;
        } else {
            t = s.sample_group(v, c, rng);
            if (t == r) continue;
            if (s.size(r) == 1 && B_cur <= B_min) continue;
            pfwd = (1.0 - p_new) * s.move_prob(v, t, c);
        }
        bool empties = (s.size(r) == 1);
        double dS = s.virtual_move(v, t);
        if (std::isinf(beta)) {
            if (dS < 0.0) { s.apply_last_virtual_move(v, t); total_dS += dS; ++nmoves; }
            continue;
        }
        if (pfwd <= 0.0) continue;
        double u_rand = rng.unif();
        double log_u = (u_rand > 0.0) ? std::log(u_rand) : -RK_INF;
        if (log_u >= -beta * dS - std::log(pfwd)) continue;
        s.apply_last_virtual_move(v, t);
        double prev = 0.0;
        if (empties) {
            prev = (d > 0.0) ? d : 0.0;
        } else {
            size_t B_after = static_cast<size_t>(s.B());
            bool rev_can = (B_after < static_cast<size_t>(s.N()) &&
                            B_after < B_max && d > 0.0);
            double p_new_rev = rev_can ? d : 0.0;
            prev = (1.0 - p_new_rev) * s.move_prob(v, r, c);
        }
        bool accept = (prev > 0.0 && log_u < -beta * dS + std::log(prev) - std::log(pfwd));
        if (accept) { total_dS += dS; ++nmoves; }
        else s.move(v, r);
    }

    // 2. Group rank label sweep
    ranked_label_mcmc_sweep(s, rng, beta, total_dS, nattempts, nmoves);

    // 3. Merge-split moves
    if (multiflip && s.B() >= 1) {
        size_t n_ms = std::max<size_t>(1, static_cast<size_t>(s.B()));
        for (size_t step = 0; step < n_ms; ++step) {
            bool try_split = (rng.unif() < 0.5);
            if (try_split) {
                if (static_cast<size_t>(s.B()) >= B_max || s.empty_group() < 0) continue;
                int r = s.random_occupied(rng);
                if (s.size(r) < 2) continue;
                ++nattempts;
                int t = s.empty_group();
                rk_prepare_empty(s, t);
                long old_ut = s.rank_of(t);
                if (!s.unique()) {
                    long ur = s.rank_of(r);
                    long init_ut = ur;
                    if (std::isinf(beta) && s.M() > 1) {
                        bool go_up = (rng.unif() < 0.5);
                        if (go_up) init_ut = (ur + 1 < s.M()) ? (ur + 1) : (ur - 1);
                        else       init_ut = (ur > 0) ? (ur - 1) : (ur + 1);
                    }
                    s.relabel_group(t, init_ut);
                }
                std::vector<int> mem = s.members(r);
                size_t nr = mem.size();
                size_t B_before = static_cast<size_t>(s.B());
                double dS = 0.0, log_q = 0.0;
                int cnt_t = 0;
                for (int v : mem) {
                    if (rng.unif() < 0.5) { dS += s.move(v, t); ++cnt_t; }
                }
                if (cnt_t == 0) { dS += s.move(mem[0], t); cnt_t = 1; }
                else if (cnt_t == static_cast<int>(nr)) { dS += s.move(mem[0], r); --cnt_t; }
                int n_gsw = std::isinf(beta) ? 8 : 3;
                for (int gsw = 0; gsw < n_gsw; ++gsw) {
                    rng.shuffle(mem);
                    for (int v : mem) {
                        int cur = s.group(v);
                        int oth = (cur == r) ? t : r;
                        if (s.size(cur) <= 1) continue;
                        double d_mv = s.virtual_move(v, oth);
                        double p_oth;
                        if (std::isinf(beta)) p_oth = (d_mv < 0.0) ? 1.0 : 0.0;
                        else {
                            double z = -beta * d_mv;
                            p_oth = (z > 35.0) ? 1.0 : (z < -35.0 ? 0.0 : 1.0 / (1.0 + std::exp(-z)));
                        }
                        if (rng.unif() < p_oth) {
                            s.apply_last_virtual_move(v, oth);
                            dS += d_mv;
                            if (gsw == n_gsw - 1) log_q += std::log(std::max(1e-300, p_oth));
                        } else {
                            if (gsw == n_gsw - 1) log_q += std::log(std::max(1e-300, 1.0 - p_oth));
                        }
                    }
                }
                if (std::isinf(beta) && !s.unique() && s.M() > 1) {
                    long ur = s.rank_of(r);
                    long best_u = s.rank_of(t);
                    double best_du = 0.0;
                    long cands[3] = {std::max<long>(0, ur - 1), ur, std::min<long>(s.M() - 1, ur + 1)};
                    for (long cu : cands) {
                        if (cu == s.rank_of(t)) continue;
                        double du = s.relabel_group_dS(t, cu);
                        if (du < best_du - 1e-11) { best_du = du; best_u = cu; }
                    }
                    if (best_u != s.rank_of(t)) dS += s.relabel_group(t, best_u);
                }
                bool accept = false;
                if (std::isinf(beta)) accept = (dS < 0.0);
                else {
                    size_t B_after = static_cast<size_t>(s.B());
                    double log_pf = -std::log(static_cast<double>(B_before)) + log_q;
                    double log_pr = -std::log(static_cast<double>(B_after) * (B_after - 1) / 2.0);
                    double log_a = -beta * dS + log_pr - log_pf;
                    accept = (log_a >= 0.0 || rng.unif() < std::exp(log_a));
                }
                if (accept) { total_dS += dS; ++nmoves; }
                else {
                    std::vector<int> mem_t = s.members(t);
                    for (int v : mem_t) s.move(v, r);
                    if (!s.unique()) s.relabel_group(t, old_ut);
                }
            } else {
                if (static_cast<size_t>(s.B()) <= B_min || s.B() < 2) continue;
                ++nattempts;
                int r = s.random_occupied(rng);
                int t = s.random_occupied(rng);
                if (r == t) continue;
                size_t B_before = static_cast<size_t>(s.B());
                std::vector<int> mem_r = s.members(r);
                double dS = s.merge(r, t);
                bool accept = false;
                if (std::isinf(beta)) accept = (dS < 0.0);
                else {
                    size_t B_after = static_cast<size_t>(s.B());
                    double log_pf = -std::log(static_cast<double>(B_before) * (B_before - 1) / 2.0);
                    double log_pr = -std::log(static_cast<double>(B_after)) -
                                    static_cast<double>(mem_r.size()) * RK_LOG2;
                    double log_a = -beta * dS + log_pr - log_pf;
                    accept = (log_a >= 0.0 || rng.unif() < std::exp(log_a));
                }
                if (accept) { total_dS += dS; ++nmoves; }
                else { for (int v : mem_r) s.move(v, r); }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Minimization. graph-tool minimizes the ranked state with the multilevel
// search of loops/multilevel.hh (merge sweeps in levels that keep a fraction
// r of the groups, single-node sweeps that keep the number of groups, and a
// bisection over the number of groups), and leaves the ranks where the groups
// were born. Here the same search also places the groups in the order after
// every level, and is followed by an annealing (ranked_search_sweep()) that
// starts from its result, which is what finds the lower description lengths.

struct RKControl {
    double r = 0.9;
    size_t merge_sweeps = 10;
    size_t mh_sweeps = 10;
    double init_r = 0.99;
    size_t init_min_iter = 8;
    size_t init_min_iter_beta = 4;
    double init_beta = 1.0;
    double c = 0.5;
    size_t max_refine = 1000;
    size_t anneal_sweeps = 400;  // annealing sweeps after the multilevel search
    double beta_start = 1.0;     // inverse temperature of the first and
    double beta_end = 4.0;       // of the last annealing sweep
    size_t quench_sweeps = 40;   // most greedy sweeps after the annealing
    size_t starts = 1;           // independent searches; the best is kept
    bool verbose = false;
};

RKControl rk_read_control(const Rcpp::List& control) {
    RKControl p;
    auto num = [&](const char* name, double def) {
        return control.containsElementNamed(name) ? Rcpp::as<double>(control[name]) : def;
    };
    auto count = [&](const char* name, size_t def) {
        double x = num(name, static_cast<double>(def));
        if (!(x >= 0.0) || !std::isfinite(x)) Rcpp::stop("control$%s must be a non-negative number", name);
        return static_cast<size_t>(x);
    };
    p.r = num("r", p.r);
    if (!(p.r > 0.0 && p.r < 1.0)) Rcpp::stop("control$r must be in (0, 1)");
    p.merge_sweeps = std::max<size_t>(1, count("merge_sweeps", p.merge_sweeps));
    p.mh_sweeps = count("mh_sweeps", p.mh_sweeps);
    p.init_r = num("init_r", p.init_r);
    p.init_min_iter = count("init_min_iter", p.init_min_iter);
    p.init_min_iter_beta = count("init_min_iter_beta", p.init_min_iter_beta);
    p.init_beta = num("init_beta", p.init_beta);
    p.c = num("c", p.c);
    p.max_refine = count("max_refine", p.max_refine);
    p.anneal_sweeps = count("anneal_sweeps", p.anneal_sweeps);
    p.beta_start = num("beta_start", p.beta_start);
    p.beta_end = num("beta_end", p.beta_end);
    if (!(p.beta_start > 0.0) || !(p.beta_end > 0.0))
        Rcpp::stop("control$beta_start and control$beta_end must be positive");
    p.quench_sweeps = count("quench_sweeps", p.quench_sweeps);
    p.starts = std::max<size_t>(1, count("starts", p.starts));
    p.verbose = control.containsElementNamed("verbose") && Rcpp::as<bool>(control["verbose"]);
    return p;
}

struct RKSnap {
    std::vector<int> b;
    std::vector<std::pair<int, long>> u;  // rank of each occupied group
};

inline RKSnap rk_save(const RankedState& st) {
    RKSnap sn;
    sn.b = st.blocks();
    sn.u.reserve(st.B());
    for (int g : st.occupied()) sn.u.emplace_back(g, st.rank_of(g));
    return sn;
}

inline void rk_restore(RankedState& st, const RKSnap& sn) {
    std::vector<long> u(std::max(2, st.N()));
    std::iota(u.begin(), u.end(), 0L);
    for (const auto& [g, x] : sn.u) u[g] = x;
    st.set_partition(sn.b, &u, true);
}

// Ranks at their best given the groups, and in the form in which the state
// is handed back: with unique ranks and distances they are 0, ..., B - 1.
void rk_settle_ranks(RankedState& st, RKRng& rng, int passes) {
    ranked_optimize_u(st, rng, passes);
    if (!st.distance() || st.B() <= 1) return;
    if (st.unique()) {
        rk_pack_ranks(st);
        return;
    }
    // ranks that may repeat: closing the gaps between them usually helps
    double S0 = st.entropy();
    std::vector<int> occ = rk_groups_by_rank(st);
    std::vector<long> old(occ.size());
    for (size_t i = 0; i < occ.size(); ++i) old[i] = st.rank_of(occ[i]);
    rk_respace_ranks(st, 1, 0);
    if (st.entropy() > S0 - 1e-9) st.assign_ranks_same_order(occ, old);
}

class RankedMultilevel {
public:
    RankedMultilevel(RankedState& s, RKRng& rng, const RKControl& p) : _s(s), _rng(rng), _p(p) {}

    bool metropolis(double dS, double beta) {
        if (std::isinf(beta)) return dS < 0;
        double a = -beta * dS;
        return a > 0 || _rng.unif() < std::exp(a);
    }

    void mh_sweep(double beta, size_t B_min, size_t B_max, bool& moved) {
        size_t N = _s.N();
        size_t B = _s.B();
        if (B == 1 || (B == N && B_min == B)) return;
        _vs.resize(N);
        std::iota(_vs.begin(), _vs.end(), 0);
        _rng.shuffle(_vs);
        for (int v : _vs) {
            int r = _s.group(v);
            int s = _s.sample_group_fast(v, 0.0, _rng);
            if (s == r) continue;
            int dB = (_s.size(s) == 0 ? 1 : 0) - (_s.size(r) == 1 ? 1 : 0);
            size_t Bc = _s.B();
            if ((dB < 0 && Bc + dB < B_min) || (dB > 0 && Bc + dB > B_max)) continue;
            double dS = _s.virtual_move(v, s);
            if (metropolis(dS, beta)) {
                _s.apply_last_virtual_move(v, s);
                moved = true;
            }
        }
    }

    void merge_sweep(size_t B_target, bool strict, size_t B_max) {
        const auto& occ = _s.occupied();
        size_t B_occ = occ.size();
        if (B_occ <= 1) return;
        std::vector<int> rlist = occ;
        std::vector<std::pair<int, int>> pairs;
        std::vector<double> dSs;
        pairs.reserve(B_occ);
        dSs.reserve(B_occ);
        std::vector<int> past;
        for (int r : rlist) {
            int best = r;
            double best_dS = RK_INF;
            past.clear();
            auto try_target = [&](int s) {
                if (s == r || std::find(past.begin(), past.end(), s) != past.end()) return;
                double dS = _s.virtual_merge(r, s);
                if (dS < best_dS) { best = s; best_dS = dS; }
                past.push_back(s);
            };
            auto find_candidates = [&](double c_val) {
                const auto& vs = _s.members(r);
                for (size_t i = 0; i < _p.merge_sweeps; ++i)
                    try_target(_s.sample_group_fast(vs[_rng.index(vs.size())], c_val, _rng));
            };
            find_candidates(0.0);
            if (best == r) find_candidates(_p.c);
            if (best == r) {
                size_t tries = std::min(_p.merge_sweeps, B_occ - 1);
                for (size_t i = 0; i < tries; ++i) {
                    int s = occ[_rng.index(B_occ - 1)];
                    if (s == r) s = occ[B_occ - 1];
                    try_target(s);
                }
            }
            if (best != r) {
                pairs.emplace_back(r, best);
                dSs.push_back(best_dS);
            }
        }

        std::vector<size_t> pis(pairs.size());
        std::iota(pis.begin(), pis.end(), 0);
        _rng.shuffle(pis);
        auto cmp = [&](size_t i, size_t j) { return dSs[i] > dSs[j]; };
        std::priority_queue<size_t, std::vector<size_t>, decltype(cmp)> queue(cmp, std::move(pis));

        _root.assign(std::max(2, _s.N()), -1);
        auto get_root = [&](int r) {
            int x = r;
            while (_root[x] >= 0 && _root[x] != x) x = _root[x];
            if (x != r) _root[r] = x;
            return x;
        };

        while (static_cast<size_t>(_s.B()) > B_target && !queue.empty()) {
            size_t i = queue.top();
            queue.pop();
            int s = pairs[i].first;
            int t = get_root(pairs[i].second);
            if (s == t || _s.size(s) == 0 || _s.size(t) == 0) continue;
            double ndS = _s.virtual_merge(s, t);
            if (!queue.empty() && ndS > dSs[queue.top()]) {
                dSs[i] = ndS;
                queue.push(i);
                continue;
            }
            if (ndS > 0 && strict && static_cast<size_t>(_s.B()) < B_max) break;
            _root[s] = t;
            _s.merge(s, t);
        }
    }

    void merge_and_sweep(bool strict, size_t B_min, size_t B_max) {
        size_t B = _s.B();
        // graph-tool also caps this at B_max, which takes a state with many
        // more groups there in one step; going down by levels fits better.
        size_t Bnext = std::max(std::min(B - 1, size_t(std::round(B * _p.r))), B_min);
        size_t stalled = 0;
        while (static_cast<size_t>(_s.B()) > Bnext) {
            size_t before = _s.B();
            merge_sweep(Bnext, strict, B_max);
            if (strict && static_cast<size_t>(_s.B()) <= B_max) break;
            if (static_cast<size_t>(_s.B()) == before && ++stalled > 100) break;
            Rcpp::checkUserInterrupt();
        }
        // placing the groups is cheap when the ranks are free, and costs
        // about as much as the sweeps when they are not
        const bool free_ranks = rk_free_ranks(_s);
        if (free_ranks && static_cast<size_t>(_s.B()) != B) ranked_optimize_u(_s, _rng, 1);
        for (size_t i = 0; i < _p.mh_sweeps; ++i) {
            bool moved = false;
            mh_sweep(RK_INF, Bnext, B_max, moved);
            if (!moved) break;
        }
        rk_settle_ranks(_s, _rng, free_ranks ? 2 : 1);
    }

    void single_move_init(size_t B_min, size_t B_max) {
        size_t i = 0, Bprev;
        do {
            double beta = (i < _p.init_min_iter_beta) ? _p.init_beta : RK_INF;
            Bprev = _s.B();
            bool moved = false;
            mh_sweep(beta, B_min, B_max, moved);
            if (i % 2 == 1) ranked_optimize_u(_s, _rng, 1);
            ++i;
            Rcpp::checkUserInterrupt();
        } while ((i < _p.init_min_iter || _s.B() / double(Bprev) < _p.init_r) &&
                 static_cast<size_t>(_s.B()) > B_min);
        rk_settle_ranks(_s, _rng, 2);
    }

    void put_cache() {
        double S = _s.entropy();
        _cache[_s.B()] = {S, rk_save(_s)};
        if (_p.verbose) Rprintf("  B = %d: %.4f\n", _s.B(), S);
    }

    double get_cache(size_t B) {
        auto& c = _cache.at(B);
        rk_restore(_s, c.second);
        return c.first;
    }

    double get_S(size_t B, size_t B_max) {
        auto it = _cache.lower_bound(B);
        if (it == _cache.end())
            Rcpp::stop("Internal error: no cached partition at or above B = %d", int(B));
        if (it->first == B) return it->second.first;
        get_cache(it->first);
        while (static_cast<size_t>(_s.B()) > B) {
            size_t before = _s.B();
            merge_and_sweep(false, B, B_max);
            if (static_cast<size_t>(_s.B()) == before)
                Rcpp::stop("Internal error: multilevel search could not merge groups");
            put_cache();
        }
        return _cache[B].first;
    }

    size_t random_mid(size_t a, size_t b) {
        if (a == b || b - a < 2) return a;
        return a + 1 + _rng.index(b - a - 1);
    }

    // BisectionSearch::search with random midpoints (random_bisection = True)
    void bisection(size_t x_min, size_t x_max, size_t B_max) {
        auto f = [&](size_t B) { return get_S(B, B_max); };
        size_t x_mid = random_mid(x_min, x_max);
        double f_max = f(x_max);
        double f_min = f(x_min);
        double f_mid = f(x_mid);
        while (f_mid > f_min || f_mid > f_max) {
            if (f_min < f_max) {
                x_max = x_mid;
                f_max = f_mid;
                x_mid = random_mid(x_min, x_mid);
            } else {
                x_min = x_mid;
                f_min = f_mid;
                x_mid = random_mid(x_mid, x_max);
            }
            f_mid = f(x_mid);
            if (x_min == x_mid && (x_max - x_mid) <= 1) break;
        }
        while (x_max - x_mid > 1) {
            bool upper = x_max - x_mid > x_mid - x_min;
            size_t x = upper ? random_mid(x_mid, x_max) : random_mid(x_min, x_mid);
            double f_x = f(x);
            if (f_x < f_mid) {
                if (upper) { x_min = x_mid; f_min = f_mid; }
                else { x_max = x_mid; f_max = f_mid; }
                x_mid = x;
                f_mid = f_x;
            } else {
                if (upper) { x_max = x; f_max = f_x; }
                else { x_min = x; f_min = f_x; }
            }
        }
    }

    // Every node in its own group. The order starts from the balance of
    // in- and out-degrees: sources first, sinks last.
    void spread() {
        int N = _s.N();
        std::vector<int> ord(N);
        std::iota(ord.begin(), ord.end(), 0);
        std::vector<double> sc(N);
        for (int v = 0; v < N; ++v) {
            double ko = static_cast<double>(_s.out_degree(v)), ki = static_cast<double>(_s.in_degree(v));
            sc[v] = (ki - ko) / (ki + ko + 1.0);
        }
        std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return sc[a] < sc[b]; });
        std::vector<long> u(std::max(2, N), 0);
        long M = _s.M();
        for (int i = 0; i < N; ++i) {
            long x = i;
            if (!_s.unique() && M < N) x = (static_cast<long>(i) * M) / N;
            u[ord[i]] = x;
        }
        std::vector<int> b(N);
        std::iota(b.begin(), b.end(), 0);
        _s.set_partition(b, &u, true);
        rk_settle_ranks(_s, _rng, 2);
    }

    double stage_multilevel(size_t B_min, size_t B_max) {
        size_t N = _s.N();
        B_max = std::min(N, B_max);
        B_min = std::min(std::max<size_t>(1, B_min), B_max);
        _cache.clear();
        if (B_min == 1) {
            _s.set_partition(std::vector<int>(N, 0));
            put_cache();
        }
        spread();
        put_cache();
        single_move_init(B_min, B_max);
        B_max = std::min<size_t>(_s.B(), B_max);
        if (_cache.find(_s.B()) == _cache.end()) put_cache();
        size_t B_max_search = std::max(B_max, B_min);
        bisection(B_min, B_max_search, B_max_search);

        double best = RK_INF;
        size_t best_B = 0;
        for (const auto& [B, c] : _cache) {
            if (B < B_min || B > B_max_search) continue;
            if (c.first < best) { best = c.first; best_B = B; }
        }
        double S = get_cache(best_B);
        _cache.clear();
        return S;
    }

    double refine(double S, size_t B_min, size_t B_max, double epsilon) {
        size_t iter = 0;
        while (iter++ < _p.max_refine) {
            merge_and_sweep(true, B_min, B_max);
            double S_new = _s.entropy();
            double dS = S_new - S;
            S = S_new;
            if (std::abs(dS) <= epsilon) break;
        }
        return S;
    }

private:
    RankedState& _s;
    RKRng& _rng;
    RKControl _p;
    std::vector<int> _vs, _root;
    std::map<size_t, std::pair<double, RKSnap>> _cache;
};

// One sweep of the annealing at inverse temperature beta: single-node moves,
// the ranks, and merges and splits of whole groups. Moves are accepted with
// probability min(1, exp(-beta dS)) and the proposals are not corrected for,
// so this is a search and not a sampler; in exchange a rejected move costs
// one evaluation, and a merge costs the groups next to it, not its nodes.
void ranked_search_sweep(RankedState& s, RKRng& rng, double beta, double c,
                         size_t B_min, size_t B_max, std::vector<int>& vs) {
    const int N = s.N();
    const bool free_ranks = rk_free_ranks(s);
    auto metropolis = [&](double dS) {
        if (std::isnan(dS)) return false;
        double a = -beta * dS;
        return a > 0 || rng.unif() < std::exp(a);
    };

    // 1. Single nodes
    vs.resize(N);
    std::iota(vs.begin(), vs.end(), 0);
    rng.shuffle(vs);
    for (int v : vs) {
        int r = s.group(v);
        int t = s.sample_group_fast(v, c, rng);
        if (t == r || s.size(t) == 0) continue;
        if (s.size(r) == 1 && static_cast<size_t>(s.B()) <= B_min) continue;
        double dS = s.virtual_move(v, t);
        if (metropolis(dS)) s.apply_last_virtual_move(v, t);
    }

    // 2. Ranks: at their best given the groups if they are free, else moved
    //    at the same temperature
    if (free_ranks) {
        rk_order_pass(s, rng);
    } else {
        double tot = 0.0;
        size_t na = 0, nm = 0;
        ranked_label_mcmc_sweep(s, rng, beta, tot, na, nm);
    }

    // 3. Merges and splits
    size_t n_ms = std::max<size_t>(1, static_cast<size_t>(s.B()));
    std::vector<int> mem;
    for (size_t step = 0; step < n_ms; ++step) {
        size_t B = static_cast<size_t>(s.B());
        if (rng.unif() < 0.5) {
            if (B >= B_max || B >= static_cast<size_t>(N) || s.empty_group() < 0) continue;
            int r = s.random_occupied(rng);
            if (s.size(r) < 2) continue;
            int t = s.empty_group();
            long ur = s.rank_of(r);
            // ranks the new group may take: next to r, or tied with it
            long cands[3];
            int nc = 0;
            if (free_ranks) {
                auto taken = [&](long x) {
                    for (int g : s.occupied()) if (s.rank_of(g) == x) return true;
                    return false;
                };
                if (!s.unique()) cands[nc++] = ur;
                if (!taken(ur - 1)) cands[nc++] = ur - 1;
                if (!taken(ur + 1)) cands[nc++] = ur + 1;
            } else if (!s.unique()) {
                cands[nc++] = ur;
                if (ur > 0) cands[nc++] = ur - 1;
                if (ur + 1 < s.M()) cands[nc++] = ur + 1;
            } else {
                rk_prepare_empty(s, t);
                cands[nc++] = s.rank_of(t);
            }
            if (nc == 0) continue;
            s.set_empty_rank(t, cands[rng.index(nc)]);
            mem = s.members(r);
            rng.shuffle(mem);
            double dS = 0.0;
            dS += s.move(mem[0], t);
            for (size_t i = 2; i < mem.size(); ++i)
                if (rng.unif() < 0.5) dS += s.move(mem[i], t);
            for (int sw = 0; sw < 2; ++sw)
                for (int v : mem) rk_ms_gibbs(s, v, r, t, beta, -1, rng, dS);
            if (nc > 1) {
                long best_u = s.rank_of(t);
                double best_du = -1e-11;
                for (int i = 0; i < nc; ++i) {
                    if (cands[i] == s.rank_of(t)) continue;
                    double du = s.relabel_group_dS(t, cands[i]);
                    if (du < best_du) { best_du = du; best_u = cands[i]; }
                }
                if (best_u != s.rank_of(t)) dS += s.relabel_group(t, best_u);
            }
            if (!metropolis(dS)) s.merge(t, r);
        } else {
            if (B < 2 || B <= B_min) continue;
            int r = s.random_occupied(rng);
            const auto& mr = s.members(r);
            int t = s.sample_group_fast(mr[rng.index(mr.size())], c, rng);
            if (t == r || s.size(t) == 0) continue;
            double dS = s.virtual_merge(r, t);
            if (metropolis(dS)) s.merge(r, t);
        }
    }
}

// Annealing from the current state, then greedy sweeps. Returns the
// description length.
double ranked_anneal(RankedState& st, RKRng& rng, size_t B_min, size_t B_max,
                     bool refine, double epsilon, const RKControl& p) {
    double tot_dS = 0.0;
    size_t na = 0, nm = 0;
    size_t n = p.anneal_sweeps;
    const bool free_ranks = rk_free_ranks(st);
    std::vector<int> vs;
    for (size_t sw = 0; sw < n; ++sw) {
        double f = (n > 1) ? static_cast<double>(sw) / static_cast<double>(n - 1) : 1.0;
        double beta = p.beta_start * std::pow(p.beta_end / p.beta_start, f);
        ranked_search_sweep(st, rng, beta, p.c, B_min, B_max, vs);
        if (sw % 10 == 9 && (free_ranks || sw % 50 == 49)) rk_settle_ranks(st, rng, 1);
        if (sw % 16 == 0) Rcpp::checkUserInterrupt();
    }
    rk_settle_ranks(st, rng, 3);
    double cur_S = st.entropy();
    int no_imp = 0;
    for (size_t sw = 0; sw < p.quench_sweeps; ++sw) {
        ranked_flat_mcmc_sweep(st, rng, RK_INF, 0.5, 0.05, true, B_min, B_max, tot_dS, na, nm);
        if (sw % 4 == 0) rk_settle_ranks(st, rng, 4);
        double new_S = st.entropy();
        if (new_S < cur_S - epsilon) {
            cur_S = new_S;
            no_imp = 0;
        } else if (++no_imp >= 5) {
            break;
        }
    }
    if (refine) ranked_greedy_sweeps(st, rng, B_min, B_max, 6, epsilon);
    rk_settle_ranks(st, rng, 8);
    return st.entropy();
}

double ranked_minimize_flat(RankedState& st, RKRng& rng, size_t B_min, size_t B_max,
                            bool refine, double epsilon, const RKControl& p,
                            std::vector<std::pair<std::vector<int>, std::vector<long>>>* cps = nullptr) {
    int N = st.N();
    auto record_cp = [&]() {
        if (!cps) return;
        auto [eb, eu] = st.external_blocks_and_u();
        std::vector<int> b(N);
        for (int i = 0; i < N; ++i) b[i] = eb[i] - 1;
        std::vector<long> u(eu.size());
        for (int i = 0; i < eu.size(); ++i) u[i] = static_cast<long>(eu[i]);
        cps->push_back({std::move(b), std::move(u)});
    };
    if (N <= 1) {
        std::vector<int> b(N, 0);
        st.set_partition(b);
        record_cp();
        return st.entropy();
    }
    B_min = std::max<size_t>(1, std::min<size_t>(B_min, static_cast<size_t>(N)));
    B_max = std::max<size_t>(B_min, std::min<size_t>(B_max, static_cast<size_t>(N)));

    RKSnap best;
    double best_S = RK_INF;
    auto consider = [&](double S) {
        if (S < best_S) { best_S = S; best = rk_save(st); }
    };
    for (size_t start = 0; start < p.starts; ++start) {
        {
            RankedMultilevel ml(st, rng, p);
            double S = ml.stage_multilevel(B_min, B_max);
            if (refine) S = ml.refine(S, B_min, B_max, epsilon);
            if (p.verbose) Rprintf("multilevel: B = %d, S = %.4f\n", st.B(), S);
            consider(S);
        }
        if (p.anneal_sweeps > 0) {
            double S = ranked_anneal(st, rng, B_min, B_max, refine, epsilon, p);
            if (p.verbose) Rprintf("annealing: B = %d, S = %.4f\n", st.B(), S);
            consider(S);
        }
    }
    rk_restore(st, best);

    if (!st.distance() && st.B() > 0) {
        // Compress distinct ranks to contiguous 0..K-1 (exact ordinal symmetry)
        // and orient so upstream >= downstream.
        bool flip = (st.Es()[2] > st.Es()[0]);
        rk_respace_ranks(st, 1, 0);
        if (flip) {
            std::vector<int> occ = st.occupied();
            long K = 0;
            for (int g : occ) K = std::max(K, st.rank_of(g) + 1);
            std::vector<long> new_u(occ.size());
            for (size_t i = 0; i < occ.size(); ++i) new_u[i] = K - 1 - st.rank_of(occ[i]);
            for (size_t i = 0; i < occ.size(); ++i)
                st.relabel_group(occ[i], -1000000 - static_cast<long>(i));
            for (size_t i = 0; i < occ.size(); ++i)
                st.relabel_group(occ[i], new_u[i]);
        }
    } else if (st.distance() && st.unique()) {
        // the rank of a group is its label
        rk_pack_ranks(st);
        rk_labels_to_ranks(st);
    }
    record_cp();
    return st.entropy();
}

// ---------------------------------------------------------------------------
// Nested Ranked SBM (level 0 = RankedState(is_top=false), levels 1..L-1 = DenseUndirLevel)

class NestedRankedSBM {
public:
    NestedRankedSBM(const Graph& graph, bool distance, bool unique, long M_pos,
                    bool dc, bool dist)
        : _base(graph, distance, unique, M_pos, dc, dist, false) {}

    void build(const std::vector<std::vector<int>>& bs, const std::vector<long>* u_in = nullptr) {
        if (bs.size() < 2)
            Rcpp::stop("Nested ranked state requires at least 2 hierarchy levels");
        _base.set_partition(bs[0], u_in);
        rebuild_upper_with_bs(bs);
    }

    void rebuild_upper_with_bs(const std::vector<std::vector<int>>& bs) {
        _upper.clear();
        int L = static_cast<int>(bs.size());
        std::vector<std::tuple<int, int, long>> cur_edges;
        int cur_N = _base.coarsen_undirected(cur_edges);
        for (int l = 1; l < L; ++l) {
            bool is_top = (l == L - 1);
            DenseUndirLevel ulv(cur_N, is_top);
            ulv.set_edges(std::move(cur_edges));
            ulv.set_partition(bs[l]);
            if (l + 1 < L) cur_N = ulv.coarsen_undirected(cur_edges);
            _upper.push_back(std::move(ulv));
        }
    }

    void rebuild_upper_keep_bs() {
        std::vector<std::vector<int>> bs = save_bs();
        rebuild_upper_with_bs(bs);
    }

    int num_levels() const { return 1 + static_cast<int>(_upper.size()); }
    RankedState& base() { return _base; }
    const RankedState& base() const { return _base; }
    DenseUndirLevel& upper(int idx) { return _upper[idx]; }

    std::vector<double> level_entropies() const {
        std::vector<double> out(1 + _upper.size());
        out[0] = _base.entropy(true);
        for (size_t i = 0; i < _upper.size(); ++i) out[i + 1] = _upper[i].entropy();
        return out;
    }

    double entropy() const {
        double S = _base.entropy(true);
        for (const auto& u : _upper) S += u.entropy();
        return S;
    }

    std::vector<std::vector<int>> save_bs() const {
        std::vector<std::vector<int>> bs;
        bs.reserve(1 + _upper.size());
        auto [eb0, eu0] = _base.external_blocks_and_u();
        (void)eu0;
        std::vector<int> b0(eb0.size());
        for (int i = 0; i < eb0.size(); ++i) b0[i] = eb0[i] - 1;
        bs.push_back(std::move(b0));
        for (const auto& u : _upper) {
            Rcpp::IntegerVector eb = u.external_blocks_r();
            std::vector<int> bl(eb.size());
            for (int i = 0; i < eb.size(); ++i) bl[i] = eb[i] - 1;
            bs.push_back(std::move(bl));
        }
        return bs;
    }

    Rcpp::List external_bs_r() const {
        Rcpp::List out(1 + _upper.size());
        out[0] = _base.external_blocks_and_u().first;
        for (size_t i = 0; i < _upper.size(); ++i) out[i + 1] = _upper[i].external_blocks_r();
        return out;
    }

    Rcpp::NumericVector external_u_r() const {
        return _base.external_blocks_and_u().second;
    }

    // Build greedy optimal undirected hierarchy above base partition b0 + ranks u0
    void optimize_from_base(const std::vector<int>& b0, const std::vector<long>& u0,
                            RKRng& rng, double epsilon) {
        _base.set_partition(b0, &u0);
        _upper.clear();
        std::vector<std::tuple<int, int, long>> cur_edges;
        int cur_N = _base.coarsen_undirected(cur_edges);
        if (cur_N <= 1) {
            DenseUndirLevel ulv(cur_N, true);
            ulv.set_edges(std::move(cur_edges));
            ulv.set_partition(std::vector<int>(cur_N, 0));
            _upper.push_back(std::move(ulv));
            return;
        }
        while (cur_N > 1) {
            DenseUndirLevel ulv(cur_N, true);
            ulv.set_edges(cur_edges);
            // Fast greedy minimization of dense undirected upper level (starts from B=1 + singletons)
            std::vector<int> best_b(cur_N, 0);
            ulv.set_partition(best_b);
            double best_S = ulv.entropy();
            if (cur_N > 2) {
                // Start from min(cur_N, 8) groups and run fast greedy vertex moves + merges
                int k0 = std::min(cur_N, 8);
                std::vector<int> b_init(cur_N);
                for (int i = 0; i < cur_N; ++i) b_init[i] = i % k0;
                ulv.set_partition(b_init);
                std::vector<int> uvs(cur_N);
                std::iota(uvs.begin(), uvs.end(), 0);
                for (int sw = 0; sw < 12; ++sw) {
                    bool moved = false;
                    rng.shuffle(uvs);
                    for (int v : uvs) {
                        int r = ulv.group(v);
                        int best_t = r;
                        double best_d = -1e-10;
                        std::vector<int> occ = ulv.occupied();
                        for (int t : occ) {
                            if (t == r) continue;
                            double d = ulv.virtual_move(v, t);
                            if (d < best_d) { best_d = d; best_t = t; }
                        }
                        if (ulv.size(r) > 1 && ulv.empty_group() >= 0) {
                            int e_g = ulv.empty_group();
                            double d = ulv.virtual_move(v, e_g);
                            if (d < best_d) { best_d = d; best_t = e_g; }
                        }
                        if (best_t != r) { ulv.move(v, best_t); moved = true; }
                    }
                    if (!moved) break;
                }
                // Try pairwise merges while improving
                while (ulv.B() > 1) {
                    std::vector<int> occ = ulv.occupied();
                    int mr = -1, mt = -1;
                    double mdS = -1e-10;
                    for (size_t i = 0; i < occ.size(); ++i) {
                        for (size_t j = i + 1; j < occ.size(); ++j) {
                            double dS = ulv.virtual_merge(occ[i], occ[j]);
                            if (dS < mdS) { mdS = dS; mr = occ[i]; mt = occ[j]; }
                        }
                    }
                    if (mr < 0) break;
                    ulv.merge(mr, mt);
                }
                double s_try = ulv.entropy();
                if (s_try < best_S - 1e-10) { best_S = s_try; best_b = ulv.blocks(); }
            }
            ulv.set_partition(best_b);
            if (ulv.B() >= cur_N) {
                ulv.set_partition(std::vector<int>(cur_N, 0));
            }
            if (ulv.B() == 1) {
                _upper.push_back(std::move(ulv));
                break;
            }
            std::vector<int> bl_ext;
            {
                Rcpp::IntegerVector eb = ulv.external_blocks_r();
                bl_ext.resize(eb.size());
                for (int i = 0; i < eb.size(); ++i) bl_ext[i] = eb[i] - 1;
            }
            DenseUndirLevel ulv_mid(cur_N, false);
            ulv_mid.set_edges(std::move(cur_edges));
            ulv_mid.set_partition(bl_ext);
            cur_N = ulv_mid.coarsen_undirected(cur_edges);
            _upper.push_back(std::move(ulv_mid));
        }
        (void)rng;
        (void)epsilon;
    }

    void refine_joint(RKRng& rng, size_t B_min, size_t B_max, double epsilon) {
        double best_S = entropy();
        std::vector<int> vs(_base.N());
        std::iota(vs.begin(), vs.end(), 0);
        for (int pass = 0; pass < 3; ++pass) {
            bool improved = false;
            rng.shuffle(vs);
            for (int v : vs) {
                int r = _base.group(v);
                size_t B_cur = static_cast<size_t>(_base.B());
                rk_hash_set<int> cands;
                for (int k = 0; k < 4; ++k) cands.insert(_base.sample_group(v, 0.5, rng));
                cands.erase(r);
                int best_t = r;
                double best_cS = best_S - 1e-8;
                for (int t : cands) {
                    if (_base.size(r) == 1 && B_cur <= B_min) continue;
                    double d0 = _base.virtual_move(v, t);
                    if (d0 > 20.0) continue;
                    if (_base.size(r) == 1 || _base.size(t) == 0) continue;  // fixed-B fast step
                    _base.apply_last_virtual_move(v, t);
                    rebuild_upper_keep_bs();
                    double cS = entropy();
                    _base.move(v, r);
                    rebuild_upper_keep_bs();
                    if (cS < best_cS) { best_cS = cS; best_t = t; }
                }
                if (best_t != r) {
                    _base.move(v, best_t);
                    rebuild_upper_keep_bs();
                    best_S = entropy();
                    improved = true;
                }
            }
            ranked_optimize_u(_base, rng, 6);
            double s_u = entropy();
            if (s_u < best_S - 1e-8) { best_S = s_u; improved = true; }
            if (!improved) break;
        }
        (void)B_max;
        (void)epsilon;
    }

    // Ranks of the level-0 groups, by group label
    std::vector<long> save_u() const {
        auto [eb0, eu0] = _base.external_blocks_and_u();
        (void)eb0;
        std::vector<long> u(eu0.size());
        for (int i = 0; i < eu0.size(); ++i) u[i] = static_cast<long>(eu0[i]);
        return u;
    }

    // With distance = TRUE and unique = TRUE the rank of a group is its label
    // (set_partition() enforces it). Relabels the groups of level 0 in rank
    // order, and the nodes of level 1 with them, so that the hierarchy can be
    // rebuilt or handed back to R without losing the order.
    static void labels_to_ranks(std::vector<std::vector<int>>& bs, std::vector<long>& u) {
        size_t B = u.size();
        std::vector<int> by_rank(B);
        std::iota(by_rank.begin(), by_rank.end(), 0);
        std::stable_sort(by_rank.begin(), by_rank.end(),
                         [&](int x, int y) { return u[x] < u[y]; });
        std::vector<int> perm(B);
        for (size_t i = 0; i < B; ++i) perm[by_rank[i]] = static_cast<int>(i);
        for (int& x : bs[0]) x = perm[x];
        if (bs.size() > 1) {
            std::vector<int> b1(B);
            for (size_t g = 0; g < B; ++g) b1[perm[g]] = bs[1][g];
            bs[1] = std::move(b1);
        }
        for (size_t g = 0; g < B; ++g) u[g] = static_cast<long>(g);
    }

    void canonicalize() {
        if (!(_base.distance() && _base.unique())) return;
        std::vector<std::vector<int>> bs = save_bs();
        std::vector<long> u = save_u();
        bool canonical = true;
        for (size_t g = 0; g < u.size(); ++g)
            if (u[g] != static_cast<long>(g)) { canonical = false; break; }
        if (canonical) return;
        labels_to_ranks(bs, u);
        build(bs, &u);
    }

    // --- interface for rgt_nested::LevelSampler (nested_moves.h) ----------

    std::vector<int> blocks_above(int l) const {
        return rgt_nested::contiguous_blocks(_upper[l]);
    }

    // Description length of the levels above l
    double rest_entropy(int l) const {
        double S = 0.0;
        for (size_t i = static_cast<size_t>(l); i < _upper.size(); ++i) S += _upper[i].entropy();
        return S;
    }

    // Rebuild the levels above l from the groups of level l. `part` is the
    // partition of level l + 1 when the groups of level l changed; the
    // levels further up keep theirs. The replaced levels are kept for
    // restore_above(). Levels 0, ..., l stay where they are.
    void rebuild_above(int l, const std::vector<int>* part) {
        _stash.clear();
        int L = num_levels();
        if (l + 1 >= L) return;
        std::vector<std::vector<int>> ubs;
        ubs.reserve(L - l - 1);
        for (int j = l + 1; j < L; ++j)
            ubs.push_back((j == l + 1 && part != nullptr)
                              ? *part : rgt_nested::contiguous_blocks(_upper[j - 1]));
        for (int j = l + 1; j < L; ++j) _stash.push_back(std::move(_upper[j - 1]));
        _upper.erase(_upper.begin() + l, _upper.end());
        std::vector<std::tuple<int, int, long>> edges;
        int cur_N = (l == 0) ? _base.coarsen_undirected(edges)
                             : _upper[l - 1].coarsen_undirected(edges);
        for (int j = l + 1; j < L; ++j) {
            DenseUndirLevel ulv(cur_N, j == L - 1);
            ulv.set_edges(std::move(edges));
            ulv.set_partition(ubs[j - l - 1]);
            edges.clear();
            if (j + 1 < L) cur_N = ulv.coarsen_undirected(edges);
            _upper.push_back(std::move(ulv));
        }
    }

    void restore_above(int l) {
        if (_stash.empty()) return;
        _upper.erase(_upper.begin() + l, _upper.end());
        for (auto& s : _stash) _upper.push_back(std::move(s));
        _stash.clear();
    }

    void discard_stash() { _stash.clear(); }

    // The rank of a group of level 0. A new group gets a rank with it: if
    // ranks may repeat it is drawn uniformly from the M ranks. If they are
    // unique only their order enters the description length (and, with
    // distances, the ranks are 0, ..., B - 1), so the new group is inserted
    // at one of the B + 1 places in the order, chosen uniformly, and a group
    // that empties leaves the order. graph-tool leaves the rank out of the
    // proposal probability; with it the sampler matches enumeration.
    struct RankLabels {
        bool uniq;
        long M;
        bool same(const RankedState& s, int a, int b) const {
            return !uniq && s.rank_of(a) == s.rank_of(b);
        }
        long label(const RankedState& s, int g) const { return s.rank_of(g); }
        double log_open_prob(size_t B) const {
            return uniq ? -std::log(static_cast<double>(B) + 1.0)
                        : -std::log(static_cast<double>(M));
        }
        double open(RankedState& s, int t, size_t B, RKRng& rng) const {
            if (uniq) return rk_insert_rank(s, t, static_cast<long>(rng.index(B + 1)));
            s.set_empty_rank(t, static_cast<long>(rng.index(static_cast<size_t>(M))));
            return 0.0;
        }
        double close(RankedState& s, long k) const {
            return uniq ? rk_close_rank(s, k) : 0.0;
        }
        double reopen(RankedState& s, int g, long k) const {
            if (uniq) return rk_insert_rank(s, g, k);
            s.set_empty_rank(g, k);
            return 0.0;
        }
    };

    // One sweep: the moves of nested_moves.h at every level (single-node
    // moves, and merges, splits and merge-splits with multiflip), and a
    // sweep over the ranks of the level-0 groups. Every move is judged by
    // the change of the whole nested description length; a move of level l
    // costs the degree of the moved nodes plus the size of the block graphs
    // above l, and never rebuilds level l or the levels below.
    void mcmc_sweep(RKRng& rng, const rgt_nested::Opts& o,
                    const std::vector<double>& c_levels, rgt_nested::Stats& st) {
        canonicalize();
        if (_base.unique()) st.dS += rk_compact_ranks(_base);
        _upper.reserve(_upper.size() + 1);

        // 1. Level 0
        RankLabels lab{_base.unique(), _base.M()};
        rgt_nested::level_sweep(*this, 0, _base, lab, rng, c_levels[0], o, st);

        // 2. Ranks of the level-0 groups (the undirected block graph, and so
        //    every level above, does not depend on them)
        ranked_label_mcmc_sweep(_base, rng, o.beta, st.dS, st.nattempts, st.nmoves);

        // 3. Levels above
        rgt_nested::NoLabels none;
        for (int l = 1; l < num_levels(); ++l)
            rgt_nested::level_sweep(*this, l, _upper[l - 1], none, rng,
                                    c_levels[std::min<size_t>(l, c_levels.size() - 1)], o, st);
        canonicalize();
    }

private:
    RankedState _base;
    std::vector<DenseUndirLevel> _upper;
    std::vector<DenseUndirLevel> _stash;
};

std::vector<int> parse_rk_blocks(const Rcpp::IntegerVector& blocks, int N) {
    if (blocks.size() != N)
        Rcpp::stop("blocks must have length equal to number of vertices");
    std::vector<int> uniq;
    uniq.reserve(N);
    for (int i = 0; i < N; ++i) {
        int val = blocks[i];
        if (val == NA_INTEGER || val < 1)
            Rcpp::stop("blocks must contain positive integer labels");
        uniq.push_back(val);
    }
    std::sort(uniq.begin(), uniq.end());
    uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
    rk_hash_map<int, int> remap;
    for (size_t i = 0; i < uniq.size(); ++i)
        remap.emplace(uniq[i], static_cast<int>(i));
    std::vector<int> out(N);
    for (int i = 0; i < N; ++i) out[i] = remap[blocks[i]];
    return out;
}

std::vector<long> parse_rk_u(const Rcpp::NumericVector& u_r, int B_exp) {
    std::vector<long> out(std::max<int>(B_exp, static_cast<int>(u_r.size())), 0);
    for (int i = 0; i < static_cast<int>(u_r.size()); ++i) {
        if (!std::isfinite(u_r[i])) Rcpp::stop("u must contain finite integer ranks");
        out[i] = static_cast<long>(std::llround(u_r[i]));
    }
    return out;
}

}  // namespace

// [[Rcpp::export]]
double cpp_ranked_entropy(SEXP pointer, Rcpp::IntegerVector blocks,
                          Rcpp::NumericVector u, bool distance, bool unique,
                          double M_pos, bool degree_corrected, bool distributed,
                          bool include_label_dl, double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    RankedState st(graph, distance, unique, static_cast<long>(M_pos),
                   degree_corrected, distributed, true);
    auto b = parse_rk_blocks(blocks, N);
    auto uv = parse_rk_u(u, N);
    st.set_partition(b, u.size() > 0 ? &uv : nullptr);
    return st.entropy(include_label_dl);
}

// [[Rcpp::export]]
Rcpp::List cpp_ranked_stats(SEXP pointer, Rcpp::IntegerVector blocks,
                            Rcpp::NumericVector u, bool distance, bool unique,
                            double M_pos, bool degree_corrected, bool distributed,
                            double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    RankedState st(graph, distance, unique, static_cast<long>(M_pos),
                   degree_corrected, distributed, true);
    auto b = parse_rk_blocks(blocks, N);
    auto uv = parse_rk_u(u, N);
    st.set_partition(b, u.size() > 0 ? &uv : nullptr);
    auto es = st.Es();
    auto [eb, eu] = st.external_blocks_and_u();
    return Rcpp::List::create(
        Rcpp::Named("upstream") = static_cast<double>(es[0]),
        Rcpp::Named("lateral") = static_cast<double>(es[1]),
        Rcpp::Named("downstream") = static_cast<double>(es[2]),
        Rcpp::Named("internal") = static_cast<double>(es[3]),
        Rcpp::Named("u") = eu);
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_ranked_check_moves(SEXP pointer, Rcpp::IntegerVector blocks,
                                           Rcpp::NumericVector u, bool distance,
                                           bool unique, double M_pos,
                                           bool degree_corrected, bool distributed,
                                           int nmoves, double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    RankedState st(graph, distance, unique, static_cast<long>(M_pos),
                   degree_corrected, distributed, true);
    auto b = parse_rk_blocks(blocks, N);
    auto uv = parse_rk_u(u, N);
    st.set_partition(b, u.size() > 0 ? &uv : nullptr);
    RKRng rng;
    Rcpp::NumericVector err(nmoves);
    if (N <= 1) return err;
    double S = st.entropy();
    for (int i = 0; i < nmoves; ++i) {
        if (i % 3 == 0 && !unique && st.B() > 1) {
            // Check rank relabeling delta exactness too!
            int r = st.random_occupied(rng);
            long nu = static_cast<long>(rng.index(static_cast<size_t>(st.M())));
            double dS_v = st.relabel_group_dS(r, nu);
            double dS_a = st.relabel_group(r, nu);
            double S_new = st.entropy();
            err[i] = std::max(std::abs(dS_v - (S_new - S)), std::abs(dS_a - (S_new - S)));
            S = S_new;
        } else if (i % 7 == 1 && st.B() > 2) {
            // a whole group joins another
            int r = st.random_occupied(rng);
            int t = st.random_occupied(rng);
            if (r == t) continue;
            double dS_v = st.virtual_merge(r, t);
            double dS_a = st.merge(r, t);
            double S_new = st.entropy();
            err[i] = std::max(std::abs(dS_v - (S_new - S)), std::abs(dS_a - (S_new - S)));
            S = S_new;
        } else {
            int v = static_cast<int>(rng.index(N));
            int s = (rng.unif() < 0.2 && st.empty_group() >= 0)
                        ? st.empty_group()
                        : st.random_occupied(rng);
            double dS_v = st.virtual_move(v, s);
            double dS_a = st.move(v, s);
            double S_new = st.entropy();
            err[i] = std::max(std::abs(dS_v - (S_new - S)), std::abs(dS_a - (S_new - S)));
            S = S_new;
        }
    }
    return err;
}

// [[Rcpp::export]]
Rcpp::List cpp_ranked_minimize(SEXP pointer, bool distance, bool unique,
                               double M_pos, bool degree_corrected,
                               bool distributed, int B_min, double B_max,
                               bool refine, double epsilon, double q_max,
                               Rcpp::List control) {
    Graph& graph = get_graph(pointer);
    RKControl ctl = rk_read_control(control);
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    RankedState st(graph, distance, unique, static_cast<long>(M_pos),
                   degree_corrected, distributed, true);
    RKRng rng;
    size_t bmax = std::isinf(B_max) ? std::numeric_limits<size_t>::max()
                                    : static_cast<size_t>(B_max);
    double S = ranked_minimize_flat(st, rng, static_cast<size_t>(B_min), bmax,
                                    refine, epsilon, ctl);
    auto [eb, eu] = st.external_blocks_and_u();
    return Rcpp::List::create(
        Rcpp::Named("blocks") = eb,
        Rcpp::Named("u") = eu,
        Rcpp::Named("entropy") = S,
        Rcpp::Named("B") = st.B());
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_nested_ranked_entropy(SEXP pointer, Rcpp::List bs,
                                              Rcpp::NumericVector u, bool distance,
                                              bool unique, double M_pos,
                                              bool degree_corrected, bool distributed,
                                              double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    NestedRankedSBM nr(graph, distance, unique, static_cast<long>(M_pos),
                       degree_corrected, distributed);
    std::vector<std::vector<int>> b_vec;
    b_vec.reserve(bs.size());
    int cur_n = N;
    for (R_xlen_t l = 0; l < bs.size(); ++l) {
        Rcpp::IntegerVector x = bs[l];
        auto bl = parse_rk_blocks(x, cur_n);
        cur_n = *std::max_element(bl.begin(), bl.end()) + 1;
        b_vec.push_back(std::move(bl));
    }
    auto uv = parse_rk_u(u, N);
    nr.build(b_vec, u.size() > 0 ? &uv : nullptr);
    auto lvS = nr.level_entropies();
    return Rcpp::NumericVector(lvS.begin(), lvS.end());
}

// [[Rcpp::export]]
Rcpp::List cpp_nested_ranked_minimize(SEXP pointer, bool distance, bool unique,
                                      double M_pos, bool degree_corrected,
                                      bool distributed, int B_min, double B_max,
                                      bool refine, double epsilon, double q_max,
                                      Rcpp::List control) {
    Graph& graph = get_graph(pointer);
    RKControl ctl = rk_read_control(control);
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    // Use is_top = true on lv0 so base search respects proper B regularization
    RankedState lv0(graph, distance, unique, static_cast<long>(M_pos),
                    degree_corrected, distributed, true);
    RKRng rng;
    size_t bmax = std::isinf(B_max) ? std::numeric_limits<size_t>::max()
                                    : static_cast<size_t>(B_max);
    std::vector<std::pair<std::vector<int>, std::vector<long>>> cps;
    ranked_minimize_flat(lv0, rng, static_cast<size_t>(B_min), bmax, refine, epsilon, ctl, &cps);

    NestedRankedSBM best_nr(graph, distance, unique, static_cast<long>(M_pos),
                            degree_corrected, distributed);
    double best_S = RK_INF;
    for (const auto& [b0, u0] : cps) {
        NestedRankedSBM cand(graph, distance, unique, static_cast<long>(M_pos),
                             degree_corrected, distributed);
        cand.optimize_from_base(b0, u0, rng, epsilon);
        double s_cand = cand.entropy();
        if (s_cand < best_S) {
            best_S = s_cand;
            best_nr = std::move(cand);
        }
    }
    if (refine)
        best_nr.refine_joint(rng, static_cast<size_t>(B_min), bmax, epsilon);

    auto lvS = best_nr.level_entropies();
    return Rcpp::List::create(
        Rcpp::Named("bs") = best_nr.external_bs_r(),
        Rcpp::Named("u") = best_nr.external_u_r(),
        Rcpp::Named("level_entropy") = lvS,
        Rcpp::Named("entropy") = std::accumulate(lvS.begin(), lvS.end(), 0.0));
}

// [[Rcpp::export]]
Rcpp::List cpp_ranked_mcmc(SEXP pointer, Rcpp::IntegerVector blocks,
                           Rcpp::NumericVector u, bool distance, bool unique,
                           double M_pos, bool degree_corrected, bool distributed,
                           Rcpp::List mcmc_opts, Rcpp::List eq_opts, double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    RankedState st(graph, distance, unique, static_cast<long>(M_pos),
                   degree_corrected, distributed, true);
    auto b = parse_rk_blocks(blocks, N);
    auto uv = parse_rk_u(u, N);
    st.set_partition(b, u.size() > 0 ? &uv : nullptr);
    RKRng rng;

    double beta = Rcpp::as<double>(mcmc_opts["beta"]);
    double c = Rcpp::as<double>(mcmc_opts["c"]);
    double d = Rcpp::as<double>(mcmc_opts["d"]);
    int niter = static_cast<int>(Rcpp::as<double>(mcmc_opts["niter"]));
    bool multiflip = Rcpp::as<bool>(mcmc_opts["multiflip"]);
    size_t B_min = static_cast<size_t>(Rcpp::as<double>(mcmc_opts["B_min"]));
    double bmax_d = Rcpp::as<double>(mcmc_opts["B_max"]);
    size_t B_max = std::isinf(bmax_d) ? std::numeric_limits<size_t>::max()
                                      : static_cast<size_t>(bmax_d);

    std::string mode = Rcpp::as<std::string>(eq_opts["mode"]);
    double total_dS = 0.0;
    size_t nattempts = 0, nmoves = 0;
    int steps_done = 0;

    if (mode == "sweep") {
        for (int it = 0; it < niter; ++it) {
            ranked_flat_mcmc_sweep(st, rng, beta, c, d, multiflip, B_min, B_max,
                                   total_dS, nattempts, nmoves);
            ++steps_done;
            Rcpp::checkUserInterrupt();
        }
        auto [eb, eu] = st.external_blocks_and_u();
        return Rcpp::List::create(
            Rcpp::Named("blocks") = eb,
            Rcpp::Named("u") = eu,
            Rcpp::Named("entropy") = st.entropy(),
            Rcpp::Named("dS") = total_dS,
            Rcpp::Named("nattempts") = static_cast<double>(nattempts),
            Rcpp::Named("nmoves") = static_cast<double>(nmoves),
            Rcpp::Named("niter") = steps_done);
    }

    int wait = static_cast<int>(Rcpp::as<double>(eq_opts["wait"]));
    int nbreaks = static_cast<int>(Rcpp::as<double>(eq_opts["nbreaks"]));
    double max_niter_d = Rcpp::as<double>(eq_opts["max_niter"]);
    int max_niter = std::isinf(max_niter_d) ? std::numeric_limits<int>::max()
                                            : static_cast<int>(max_niter_d);
    int force_niter = static_cast<int>(Rcpp::as<double>(eq_opts["force_niter"]));
    double epsilon = Rcpp::as<double>(eq_opts["epsilon"]);
    bool keep_hist = Rcpp::as<bool>(eq_opts["history"]);
    bool collect = Rcpp::as<bool>(eq_opts["collect"]);
    int thin = std::max(1, static_cast<int>(Rcpp::as<double>(eq_opts["thin"])));

    std::vector<double> hist_S;
    std::vector<Rcpp::IntegerVector> samples;
    std::vector<double> sample_entropies;

    auto run_eq_loop = [&](double cur_beta, int max_it, int f_it) {
        double best_S = st.entropy();
        double worst_S = best_S;
        int no_break = 0;
        int breaks_left = nbreaks;
        for (int step = 1; step <= max_it; ++step) {
            for (int sub = 0; sub < std::max(1, niter); ++sub) {
                ranked_flat_mcmc_sweep(st, rng, cur_beta, c, d, multiflip,
                                       B_min, B_max, total_dS, nattempts, nmoves);
            }
            double S_now = st.entropy();
            ++steps_done;
            if (keep_hist) hist_S.push_back(S_now);
            if (collect && (step % thin == 0)) {
                samples.push_back(st.external_blocks_and_u().first);
                sample_entropies.push_back(S_now);
            }
            if (f_it > 0) {
                if (step >= f_it) break;
            } else {
                bool broke = false;
                if (S_now < best_S - epsilon) { best_S = S_now; broke = true; }
                if (S_now > worst_S + epsilon) { worst_S = S_now; broke = true; }
                if (broke) {
                    no_break = 0;
                } else if (++no_break >= wait) {
                    if (--breaks_left <= 0) break;
                    best_S = worst_S = S_now;
                    no_break = 0;
                }
            }
            Rcpp::checkUserInterrupt();
        }
    };

    if (mode == "anneal") {
        double beta_lo = Rcpp::as<double>(eq_opts["beta_start"]);
        double beta_hi = Rcpp::as<double>(eq_opts["beta_end"]);
        int nsteps = std::max(1, static_cast<int>(Rcpp::as<double>(eq_opts["anneal_niter"])));
        for (int i = 0; i < nsteps; ++i) {
            double frac = (nsteps == 1) ? 1.0 : static_cast<double>(i) / (nsteps - 1);
            double cur_beta = beta_lo * std::pow(beta_hi / beta_lo, frac);
            run_eq_loop(cur_beta, max_niter, force_niter);
        }
    } else {
        run_eq_loop(beta, max_niter, force_niter);
    }

    auto [eb, eu] = st.external_blocks_and_u();
    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("blocks") = eb,
        Rcpp::Named("u") = eu,
        Rcpp::Named("entropy") = st.entropy(),
        Rcpp::Named("dS") = total_dS,
        Rcpp::Named("nattempts") = static_cast<double>(nattempts),
        Rcpp::Named("nmoves") = static_cast<double>(nmoves),
        Rcpp::Named("niter") = steps_done);
    if (keep_hist) out["history"] = Rcpp::NumericVector(hist_S.begin(), hist_S.end());
    if (collect) {
        Rcpp::List s_list(samples.size());
        for (size_t i = 0; i < samples.size(); ++i) s_list[i] = samples[i];
        out["samples"] = s_list;
        out["sample_entropies"] = Rcpp::NumericVector(sample_entropies.begin(), sample_entropies.end());
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::List cpp_nested_ranked_mcmc(SEXP pointer, Rcpp::List bs, Rcpp::NumericVector u,
                                  bool distance, bool unique, double M_pos,
                                  bool degree_corrected, bool distributed,
                                  Rcpp::List mcmc_opts, Rcpp::List eq_opts,
                                  double q_max) {
    Graph& graph = get_graph(pointer);
    int N = static_cast<int>(boost::num_vertices(graph.adjacency));
    if (degree_corrected && distributed) rklog_q().init(rk_q_cache_max(q_max));
    NestedRankedSBM nr(graph, distance, unique, static_cast<long>(M_pos),
                       degree_corrected, distributed);
    std::vector<std::vector<int>> b_vec;
    b_vec.reserve(bs.size());
    int cur_n = N;
    for (R_xlen_t l = 0; l < bs.size(); ++l) {
        Rcpp::IntegerVector x = bs[l];
        auto bl = parse_rk_blocks(x, cur_n);
        cur_n = *std::max_element(bl.begin(), bl.end()) + 1;
        b_vec.push_back(std::move(bl));
    }
    auto uv = parse_rk_u(u, N);
    nr.build(b_vec, u.size() > 0 ? &uv : nullptr);
    RKRng rng;

    double beta = Rcpp::as<double>(mcmc_opts["beta"]);
    double c = Rcpp::as<double>(mcmc_opts["c"]);
    double d = Rcpp::as<double>(mcmc_opts["d"]);
    int niter = static_cast<int>(Rcpp::as<double>(mcmc_opts["niter"]));
    size_t B_min = static_cast<size_t>(Rcpp::as<double>(mcmc_opts["B_min"]));
    double bmax_d = Rcpp::as<double>(mcmc_opts["B_max"]);
    size_t B_max = std::isinf(bmax_d) ? std::numeric_limits<size_t>::max()
                                      : static_cast<size_t>(bmax_d);

    std::string mode = Rcpp::as<std::string>(eq_opts["mode"]);
    int steps_done = 0;

    rgt_nested::Opts opts;
    opts.beta = beta;
    opts.d = d;
    opts.B_min = B_min;
    opts.B_max = B_max;
    opts.multiflip = mcmc_opts.containsElementNamed("multiflip")
        ? Rcpp::as<bool>(mcmc_opts["multiflip"]) : true;
    // c of level l: c * 2^l, or the values given for the levels (graph-tool)
    std::vector<double> c_levels(nr.num_levels());
    for (size_t l = 0; l < c_levels.size(); ++l) c_levels[l] = c * std::pow(2.0, static_cast<double>(l));
    if (mcmc_opts.containsElementNamed("c_levels")) {
        Rcpp::NumericVector cv = mcmc_opts["c_levels"];
        for (size_t l = 0; l < c_levels.size() && cv.size() > 0; ++l)
            c_levels[l] = cv[std::min<R_xlen_t>(l, cv.size() - 1)];
    }
    rgt_nested::Stats stats;
    auto multiflip_counts = [&]() {
        return Rcpp::NumericVector::create(
            Rcpp::Named("split") = static_cast<double>(stats.split),
            Rcpp::Named("merge") = static_cast<double>(stats.merge),
            Rcpp::Named("mergesplit") = static_cast<double>(stats.mergesplit));
    };

    if (mode == "sweep") {
        for (int it = 0; it < niter; ++it) {
            nr.mcmc_sweep(rng, opts, c_levels, stats);
            ++steps_done;
            Rcpp::checkUserInterrupt();
        }
        return Rcpp::List::create(
            Rcpp::Named("bs") = nr.external_bs_r(),
            Rcpp::Named("u") = nr.external_u_r(),
            Rcpp::Named("entropy") = nr.entropy(),
            Rcpp::Named("dS") = stats.dS,
            Rcpp::Named("nattempts") = static_cast<double>(stats.nattempts),
            Rcpp::Named("nmoves") = static_cast<double>(stats.nmoves),
            Rcpp::Named("niter") = steps_done,
            Rcpp::Named("multiflip_accepted") = multiflip_counts());
    }

    int wait = static_cast<int>(Rcpp::as<double>(eq_opts["wait"]));
    int nbreaks = static_cast<int>(Rcpp::as<double>(eq_opts["nbreaks"]));
    double max_niter_d = Rcpp::as<double>(eq_opts["max_niter"]);
    int max_niter = std::isinf(max_niter_d) ? std::numeric_limits<int>::max()
                                            : static_cast<int>(max_niter_d);
    int force_niter = static_cast<int>(Rcpp::as<double>(eq_opts["force_niter"]));
    double epsilon = Rcpp::as<double>(eq_opts["epsilon"]);
    bool keep_hist = Rcpp::as<bool>(eq_opts["history"]);
    bool collect = Rcpp::as<bool>(eq_opts["collect"]);
    int thin = std::max(1, static_cast<int>(Rcpp::as<double>(eq_opts["thin"])));

    std::vector<double> hist_S;
    std::vector<Rcpp::List> samples;
    std::vector<double> sample_entropies;

    auto run_eq_loop = [&](double cur_beta, int max_it, int f_it) {
        double best_S = nr.entropy();
        double worst_S = best_S;
        int no_break = 0;
        int breaks_left = nbreaks;
        for (int step = 1; step <= max_it; ++step) {
            opts.beta = cur_beta;
            for (int sub = 0; sub < std::max(1, niter); ++sub) {
                nr.mcmc_sweep(rng, opts, c_levels, stats);
            }
            double S_now = nr.entropy();
            ++steps_done;
            if (keep_hist) hist_S.push_back(S_now);
            if (collect && (step % thin == 0)) {
                samples.push_back(nr.external_bs_r());
                sample_entropies.push_back(S_now);
            }
            if (f_it > 0) {
                if (step >= f_it) break;
            } else {
                bool broke = false;
                if (S_now < best_S - epsilon) { best_S = S_now; broke = true; }
                if (S_now > worst_S + epsilon) { worst_S = S_now; broke = true; }
                if (broke) {
                    no_break = 0;
                } else if (++no_break >= wait) {
                    if (--breaks_left <= 0) break;
                    best_S = worst_S = S_now;
                    no_break = 0;
                }
            }
            Rcpp::checkUserInterrupt();
        }
    };

    if (mode == "anneal") {
        double beta_lo = Rcpp::as<double>(eq_opts["beta_start"]);
        double beta_hi = Rcpp::as<double>(eq_opts["beta_end"]);
        int nsteps = std::max(1, static_cast<int>(Rcpp::as<double>(eq_opts["anneal_niter"])));
        for (int i = 0; i < nsteps; ++i) {
            double frac = (nsteps == 1) ? 1.0 : static_cast<double>(i) / (nsteps - 1);
            double cur_beta = beta_lo * std::pow(beta_hi / beta_lo, frac);
            run_eq_loop(cur_beta, max_niter, force_niter);
        }
    } else {
        run_eq_loop(beta, max_niter, force_niter);
    }

    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("bs") = nr.external_bs_r(),
        Rcpp::Named("u") = nr.external_u_r(),
        Rcpp::Named("entropy") = nr.entropy(),
        Rcpp::Named("dS") = stats.dS,
        Rcpp::Named("nattempts") = static_cast<double>(stats.nattempts),
        Rcpp::Named("nmoves") = static_cast<double>(stats.nmoves),
        Rcpp::Named("niter") = steps_done,
        Rcpp::Named("multiflip_accepted") = multiflip_counts());
    if (keep_hist) out["history"] = Rcpp::NumericVector(hist_S.begin(), hist_S.end());
    if (collect) {
        Rcpp::List s_list(samples.size());
        for (size_t i = 0; i < samples.size(); ++i) s_list[i] = samples[i];
        out["samples"] = s_list;
        out["sample_entropies"] = Rcpp::NumericVector(sample_entropies.begin(), sample_entropies.end());
    }
    return out;
}
