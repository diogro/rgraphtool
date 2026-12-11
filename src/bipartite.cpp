// rgraphtool: native C++23 flat, nested, and weighted bipartite stochastic
// block models (Yen & Larremore 2020, Phys. Rev. E 102, 032309; Peixoto 2018;
// graph-tool 3.9 pclabel parity).
//
// Copyright (C) 2026 Diogo Melo.
// Algorithms follow graph-tool by Tiago de Paula Peixoto and bipartiteSBM by
// Tzu-Chi Yen & Daniel B. Larremore. LGPL-3.0-or-later.

#include <Rcpp.h>
#include <R_ext/Random.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <string>
#include <utility>
#include <vector>
#include <boost/unordered/unordered_flat_map.hpp>
#include "graph_types.h"
#include "parallel.h"
#include "logq.h"

namespace {

template <class K, class V, class H = boost::hash<K>>
using bp_hash_map = boost::unordered_flat_map<K, V, H>;

constexpr double BP_INF = std::numeric_limits<double>::infinity();

struct BpRng {
    size_t index(size_t n) {
        return static_cast<size_t>(R_unif_index(static_cast<double>(n)));
    }
    double unif() { return unif_rand(); }
    template <class T>
    void shuffle(std::vector<T>& x) {
        for (size_t i = x.size(); i > 1; --i)
            std::swap(x[i - 1], x[index(i)]);
    }
};

struct BpMath {
    std::vector<double> lg, lg1, ln;
    explicit BpMath(size_t max_n = 262144) { ensure(max_n); }
    void ensure(size_t n) {
        if (n < lg.size()) return;
        size_t sz = std::max(n + 1, lg.empty() ? size_t(4096) : lg.size() * 2);
        size_t old = lg.size();
        lg.resize(sz);
        lg1.resize(sz);
        ln.resize(sz);
        for (size_t i = old; i < sz; ++i) {
            lg[i] = (i == 0) ? 0.0 : std::lgamma(static_cast<double>(i));
            lg1[i] = std::lgamma(static_cast<double>(i) + 1.0);
            ln[i] = (i == 0) ? 0.0 : std::log(static_cast<double>(i));
        }
    }
    inline double lgam1(int64_t n) const {
        if (n < 0) return 0.0;
        if (static_cast<size_t>(n) < lg1.size()) return lg1[n];
        return std::lgamma(static_cast<double>(n) + 1.0);
    }
    inline double logi(int64_t n) const {
        if (n <= 1) return 0.0;
        if (static_cast<size_t>(n) < ln.size()) return ln[n];
        return std::log(static_cast<double>(n));
    }
    inline double lbinom(int64_t n, int64_t k) const {
        if (k <= 0 || k >= n) return 0.0;
        if (n < k) return 0.0;
        return lgam1(n) - lgam1(k) - lgam1(n - k);
    }
};

BpMath& bp_math() {
    static BpMath m;
    return m;
}

inline uint64_t bp_pair_key(int r, int s) {
    return (static_cast<uint64_t>(static_cast<uint32_t>(r)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(s));
}

inline double bp_safe_lgamma(double x) {
    return (x <= 0.0) ? 0.0 : std::lgamma(x);
}

inline double bp_lbinom_d(double n, double k) {
    if (k <= 0.0 || k >= n || n < k) return 0.0;
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}

inline double bp_lbeta(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

// Shared log q(n, k) table (src/logq.h).
using BpLogQ = rgt_logq::LogQ;
inline BpLogQ& bp_log_q() { return rgt_logq::shared(); }

// ---------------------------------------------------------------------------
// Weighted covariate specifications (exact Peixoto 2018 / graph-tool 3.9)

enum class BpCovType : int {
    REAL_EXPONENTIAL = 0,
    REAL_NORMAL = 1,
    DISCRETE_GEOMETRIC = 2,
    DISCRETE_POISSON = 3,
    DISCRETE_BINOMIAL = 4
};

struct BpCovSpec {
    BpCovType type;
    bool micro = true;
    double p0 = NAN, p1 = NAN, p2 = NAN, p3 = NAN;
    double eps = 1e-8;
    double const_term = 0.0;
};

inline double bp_cov_neg_log_P(const BpCovSpec& c, double m, double x, double x2) {
    if (m <= 0.0) return 0.0;
    switch (c.type) {
    case BpCovType::REAL_EXPONENTIAL: {
        if (std::isnan(c.p0) && std::isnan(c.p1)) {
            if (x < c.eps || m <= 1.0) return 0.0;
            return -(bp_safe_lgamma(m) - (m - 1.0) * std::log(x));
        }
        return -(bp_safe_lgamma(m + c.p0) - bp_safe_lgamma(c.p0) +
                 c.p0 * std::log(c.p1) - (c.p0 + m) * std::log(c.p1 + x));
    }
    case BpCovType::REAL_NORMAL: {
        if (std::isnan(c.p0) && std::isnan(c.p1)) {
            double smu1 = x * (x / m);
            if (m < 2.0 || smu1 >= x2 || (x2 - smu1) < c.eps * c.eps) return 0.0;
            return -(bp_safe_lgamma((m - 1.0) / 2.0) + 0.5 * std::log(m) -
                     ((static_cast<int>(m) - 3) / 2.0) * std::log(x2 - smu1) -
                     ((m - 1.0) / 2.0) * std::log(M_PI));
        }
        double v = std::max(0.0, x2 - x * (x / m));
        double k_n = c.p1 + m;
        double nu_n = c.p3 + m;
        double diff = c.p0 - x / m;
        double nu_v_n = c.p2 * c.p3 + v + ((m * c.p1) / k_n) * diff * diff;
        return -(bp_safe_lgamma(nu_n / 2.0) - bp_safe_lgamma(c.p3 / 2.0) +
                 0.5 * (std::log(c.p1) - std::log(k_n)) +
                 0.5 * c.p3 * std::log(c.p3 * c.p2) - 0.5 * nu_n * std::log(nu_v_n) -
                 0.5 * m * std::log(M_PI));
    }
    case BpCovType::DISCRETE_GEOMETRIC: {
        if (std::isnan(c.p0) && std::isnan(c.p1))
            return bp_lbinom_d((m - 1.0) + x, x);
        return -(bp_lbeta(m + c.p0, x + c.p1) - bp_lbeta(c.p0, c.p1));
    }
    case BpCovType::DISCRETE_POISSON: {
        if (std::isnan(c.p0) && std::isnan(c.p1))
            return -(bp_safe_lgamma(x + 1.0) - x * std::log(m));
        return -(bp_safe_lgamma(x + c.p0) - (x + c.p0) * std::log(m + c.p1) -
                 bp_safe_lgamma(c.p0) + c.p0 * std::log(c.p1));
    }
    case BpCovType::DISCRETE_BINOMIAL: {
        if (std::isnan(c.p1) && std::isnan(c.p2))
            return bp_lbinom_d(m * c.p0, x);
        return -(bp_lbeta(x + c.p1, m * c.p0 - x + c.p2) - bp_lbeta(c.p1, c.p2));
    }
    }
    return 0.0;
}

std::vector<BpCovSpec> parse_cov_specs(const Rcpp::CharacterVector& types,
                                       const Rcpp::List& params,
                                       const Rcpp::NumericMatrix& W) {
    int M = types.size();
    std::vector<BpCovSpec> specs(M);
    int E = W.nrow();
    for (int m = 0; m < M; ++m) {
        std::string tp = Rcpp::as<std::string>(types[m]);
        BpCovSpec s;
        if (tp == "real-exponential") s.type = BpCovType::REAL_EXPONENTIAL;
        else if (tp == "real-normal") s.type = BpCovType::REAL_NORMAL;
        else if (tp == "discrete-geometric") s.type = BpCovType::DISCRETE_GEOMETRIC;
        else if (tp == "discrete-poisson") s.type = BpCovType::DISCRETE_POISSON;
        else if (tp == "discrete-binomial") s.type = BpCovType::DISCRETE_BINOMIAL;
        else Rcpp::stop("Unknown covariate type: %s", tp.c_str());

        Rcpp::NumericVector p = params[m];
        if (p.size() >= 1) s.p0 = p[0];
        if (p.size() >= 2) s.p1 = p[1];
        if (p.size() >= 3) s.p2 = p[2];
        if (p.size() >= 4) s.p3 = p[3];

        double min_nz = BP_INF;
        double cterm = 0.0;
        for (int i = 0; i < E; ++i) {
            double w = W(i, m);
            if (w != 0.0 && std::abs(w) < min_nz) min_nz = std::abs(w);
            if (s.type == BpCovType::DISCRETE_POISSON) {
                cterm += bp_safe_lgamma(w + 1.0);
            } else if (s.type == BpCovType::DISCRETE_BINOMIAL) {
                cterm -= bp_lbinom_d(s.p0, w);
            }
        }
        s.eps = std::isfinite(min_nz) ? (0.1 * min_nz) : 1e-8;
        s.const_term = cterm;
        specs[m] = s;
    }
    return specs;
}

// ---------------------------------------------------------------------------
// Compact bipartite graph representation (supports both base graphs and
// upper-level block multigraphs with edge multiplicities and optional weights)

struct BpEdgeEntry {
    int nbr;
    int64_t mult;
    int w_offset; // index into edge weight arrays (only for M > 0)
};

struct BpGraphData {
    int N = 0;
    int N_type[2] = {0, 0};
    int64_t E = 0;
    bool directed = false;
    std::vector<int> vtype;          // length N, values in {0, 1}
    std::vector<int64_t> deg_out;    // length N (total degree if undirected)
    std::vector<int64_t> deg_in;     // length N (unused if undirected)
    std::vector<std::vector<BpEdgeEntry>> out_adj; // for undirected: all incident edges
    std::vector<std::vector<BpEdgeEntry>> in_adj;  // only used if directed
    double edge_factor = 0.0;        // sum lgamma(A_ij + 1)
    double degree_factor = 0.0;      // sum lgamma(k_i + 1) (or in + out)

    // Optional covariates (M covariates per edge)
    int M = 0;
    std::vector<BpCovSpec> cov_specs;
    std::vector<double> edge_sum_w;   // flat [edge_id * M + m]
    std::vector<double> edge_sum_w2;  // flat [edge_id * M + m]
};

// eweight, if not empty, holds one non-negative integer multiplicity per edge
// in graph_edges() order: an edge of multiplicity m is equivalent to m
// parallel edges, and an edge of multiplicity 0 is absent.
BpGraphData build_bp_graph(const Graph& g, const Rcpp::IntegerVector& type_vec,
                           const Rcpp::NumericMatrix& W,
                           const Rcpp::CharacterVector& cov_types,
                           const Rcpp::List& cov_params,
                           const Rcpp::NumericVector& eweight) {
    BpGraphData d;
    d.N = static_cast<int>(boost::num_vertices(g.adjacency));
    d.directed = g.directed;
    if (type_vec.size() != d.N)
        Rcpp::stop("type vector length must equal number of vertices");
    d.vtype.resize(d.N);
    for (int i = 0; i < d.N; ++i) {
        int t = type_vec[i];
        if (t != 0 && t != 1) Rcpp::stop("type values must be 0 or 1");
        d.vtype[i] = t;
        d.N_type[t]++;
    }

    d.M = cov_types.size();
    if (d.M > 0) {
        d.cov_specs = parse_cov_specs(cov_types, cov_params, W);
    }
    const bool has_mult = eweight.size() > 0;
    if (has_mult) {
        if (d.M > 0)
            Rcpp::stop("edge multiplicities cannot be combined with edge covariates");
        if (static_cast<size_t>(eweight.size()) != boost::num_edges(g.adjacency))
            Rcpp::stop("eweight must have one value per edge");
        for (R_xlen_t i = 0; i < eweight.size(); ++i) {
            double m = eweight[i];
            if (!std::isfinite(m) || m < 0 || m != std::floor(m) || m > 9.0e15)
                Rcpp::stop("eweight must hold non-negative integers");
        }
    }

    d.deg_out.assign(d.N, 0);
    d.deg_in.assign(d.N, 0);
    d.out_adj.resize(d.N);
    if (d.directed) d.in_adj.resize(d.N);

    // Aggregate parallel edges between same (u, v) for faster neighbor loops
    bp_hash_map<uint64_t, int> pair_to_id;
    std::vector<std::pair<int, int>> uniq_edges;
    std::vector<int64_t> uniq_mult;

    auto erange = boost::edges(g.adjacency);
    int e_pos = 0;
    for (auto it = erange.first; it != erange.second; ++it, ++e_pos) {
        int u = static_cast<int>(it->s);
        int v = static_cast<int>(it->t);
        if (d.vtype[u] == d.vtype[v]) {
            Rcpp::stop("Graph is not bipartite: edge (%d, %d) connects same-type vertices", u + 1, v + 1);
        }
        const int64_t em = has_mult ? static_cast<int64_t>(eweight[e_pos]) : 1;
        if (em == 0)
            continue;
        int cu = u, cv = v;
        if (!d.directed && d.vtype[cu] == 1) std::swap(cu, cv);
        uint64_t key = bp_pair_key(cu, cv);
        auto found = pair_to_id.find(key);
        int id;
        if (found == pair_to_id.end()) {
            id = static_cast<int>(uniq_edges.size());
            pair_to_id.emplace(key, id);
            uniq_edges.emplace_back(cu, cv);
            uniq_mult.push_back(em);
            if (d.M > 0) {
                for (int m = 0; m < d.M; ++m) {
                    double w = W(e_pos, m);
                    d.edge_sum_w.push_back(w);
                    d.edge_sum_w2.push_back(w * w);
                }
            }
        } else {
            id = found->second;
            uniq_mult[id] += em;
            if (d.M > 0) {
                for (int m = 0; m < d.M; ++m) {
                    double w = W(e_pos, m);
                    d.edge_sum_w[id * d.M + m] += w;
                    d.edge_sum_w2[id * d.M + m] += w * w;
                }
            }
        }
        d.E += em;
        if (d.directed) {
            d.deg_out[u] += em;
            d.deg_in[v] += em;
        } else {
            d.deg_out[u] += em;
            d.deg_out[v] += em;
        }
    }

    // Tables beyond 2^21 entries would cost tens of MB per 10^6 edges when
    // edges carry counts; larger arguments fall back to std::lgamma / std::log.
    constexpr int64_t bp_table_cap = 2097152;
    bp_math().ensure(static_cast<size_t>(
        std::min<int64_t>(std::max<int64_t>(d.N + 2, d.E + 2), bp_table_cap)));

    for (size_t id = 0; id < uniq_edges.size(); ++id) {
        int u = uniq_edges[id].first;
        int v = uniq_edges[id].second;
        int64_t mult = uniq_mult[id];
        d.edge_factor += bp_math().lgam1(mult);
        int woff = (d.M > 0) ? static_cast<int>(id) * d.M : -1;
        d.out_adj[u].push_back({v, mult, woff});
        if (d.directed) {
            d.in_adj[v].push_back({u, mult, woff});
        } else {
            d.out_adj[v].push_back({u, mult, woff});
        }
    }

    for (int i = 0; i < d.N; ++i) {
        if (d.directed) {
            d.degree_factor += bp_math().lgam1(d.deg_out[i]) + bp_math().lgam1(d.deg_in[i]);
        } else {
            d.degree_factor += bp_math().lgam1(d.deg_out[i]);
        }
    }
    return d;
}

// ---------------------------------------------------------------------------
// Pair statistics for block-pair (r, s)

struct PairStat {
    int64_t e = 0;
    std::vector<double> sw;
    std::vector<double> sw2;
    PairStat() = default;
    explicit PairStat(int M) : e(0), sw(M, 0.0), sw2(M, 0.0) {}
};

// ---------------------------------------------------------------------------
// Flat Bipartite Block State (with exact O(deg(v)) incremental move_delta)

class BipartiteBlockState {
public:
    const BpGraphData* g;
    bool dc;
    bool dist;
    bool bp_edge_prior;
    bool include_edges_dl;
    bool multiset_adj;

    int B_cap = 0;
    std::vector<int> b;          // vertex -> block id in [0, B_cap)
    std::vector<int> btype;      // block -> type in {0, 1} (-1 if free)
    std::vector<int64_t> wr;     // block vertex count
    std::vector<int64_t> mr_out; // block out-degree sum (total if undirected)
    std::vector<int64_t> mr_in;  // block in-degree sum (directed only)
    int B_type[2] = {0, 0};      // active blocks per type
    std::vector<int> free_blocks;
    std::vector<int> active_by_type[2];
    std::vector<int> active_pos; // block -> index in active_by_type[btype[r]]

    // Block-pair edge counts & covariate sums.
    // Undirected: key is (r_type0, s_type1).
    // Directed:   key is (r_src, s_tgt) with btype[r_src] != btype[s_tgt].
    bp_hash_map<uint64_t, PairStat> mrs;

    // Per-block adjacency lists of neighbor blocks (for fast merge & proposal)
    std::vector<bp_hash_map<int, int64_t>> blk_nbrs;

    // Degree-distribution histograms per block (for DC distributed prior)
    // Undirected: deg_hist_out stores total degree counts.
    // Directed:   deg_hist_out stores out-degree counts, deg_hist_in stores in-degree counts.
    std::vector<bp_hash_map<int64_t, int64_t>> deg_hist_out;
    std::vector<bp_hash_map<int64_t, int64_t>> deg_hist_in;

    BipartiteBlockState(const BpGraphData* g_, const std::vector<int>& init_b,
                        bool dc_, bool dist_, bool bp_edge_prior_,
                        bool include_edges_dl_ = true,
                        bool multiset_adj_ = false)
        : g(g_), dc(dc_), dist(dist_), bp_edge_prior(bp_edge_prior_),
          include_edges_dl(include_edges_dl_), multiset_adj(multiset_adj_) {
        init_from_blocks(init_b);
    }

    inline uint64_t pair_key_for(int r, int s) const {
        if (!g->directed && btype[r] == 1) return bp_pair_key(s, r);
        return bp_pair_key(r, s);
    }

    void init_from_blocks(const std::vector<int>& init_b) {
        int N = g->N;
        B_cap = std::max(N + 2, 4);
        int max_b = 0;
        for (int v = 0; v < N; ++v) max_b = std::max(max_b, init_b[v]);
        if (max_b + 2 > B_cap) B_cap = max_b + 2;

        b.assign(N, 0);
        btype.assign(B_cap, -1);
        wr.assign(B_cap, 0);
        mr_out.assign(B_cap, 0);
        mr_in.assign(B_cap, 0);
        active_pos.assign(B_cap, -1);
        active_by_type[0].clear();
        active_by_type[1].clear();
        B_type[0] = B_type[1] = 0;
        mrs.clear();
        blk_nbrs.assign(B_cap, {});
        deg_hist_out.assign(B_cap, {});
        if (g->directed) deg_hist_in.assign(B_cap, {});
        free_blocks.clear();

        // Validate and assign vertex blocks
        for (int v = 0; v < N; ++v) {
            int r = init_b[v];
            int t = g->vtype[v];
            if (btype[r] == -1) {
                btype[r] = t;
                activate_block(r, t);
            } else if (btype[r] != t) {
                Rcpp::stop("Block %d contains vertices of both bipartite types", r + 1);
            }
            b[v] = r;
            wr[r]++;
            mr_out[r] += g->deg_out[v];
            if (g->directed) mr_in[r] += g->deg_in[v];
            if (dc && dist) {
                deg_hist_out[r][g->deg_out[v]]++;
                if (g->directed) deg_hist_in[r][g->deg_in[v]]++;
            }
        }

        for (int r = B_cap - 1; r >= 0; --r) {
            if (wr[r] == 0) {
                btype[r] = -1;
                free_blocks.push_back(r);
            }
        }

        // Populate mrs and blk_nbrs
        for (int u = 0; u < N; ++u) {
            if (!g->directed && g->vtype[u] == 1) continue; // visit each undirected edge once
            int ru = b[u];
            for (const auto& e : g->out_adj[u]) {
                int v = e.nbr;
                int rv = b[v];
                uint64_t key = pair_key_for(ru, rv);
                auto it = mrs.find(key);
                if (it == mrs.end()) {
                    it = mrs.emplace(key, PairStat(g->M)).first;
                }
                it->second.e += e.mult;
                for (int m = 0; m < g->M; ++m) {
                    it->second.sw[m] += g->edge_sum_w[e.w_offset + m];
                    it->second.sw2[m] += g->edge_sum_w2[e.w_offset + m];
                }
                blk_nbrs[ru][rv] += e.mult;
                blk_nbrs[rv][ru] += e.mult;
            }
        }
    }

    void activate_block(int r, int t) {
        btype[r] = t;
        active_pos[r] = static_cast<int>(active_by_type[t].size());
        active_by_type[t].push_back(r);
        B_type[t]++;
    }

    void deactivate_block(int r) {
        int t = btype[r];
        int pos = active_pos[r];
        int last = active_by_type[t].back();
        active_by_type[t][pos] = last;
        active_pos[last] = pos;
        active_by_type[t].pop_back();
        active_pos[r] = -1;
        btype[r] = -1;
        B_type[t]--;
        free_blocks.push_back(r);
    }

    int pop_free_block() {
        if (free_blocks.empty()) {
            int old_cap = B_cap;
            B_cap *= 2;
            btype.resize(B_cap, -1);
            wr.resize(B_cap, 0);
            mr_out.resize(B_cap, 0);
            mr_in.resize(B_cap, 0);
            active_pos.resize(B_cap, -1);
            blk_nbrs.resize(B_cap);
            deg_hist_out.resize(B_cap);
            if (g->directed) deg_hist_in.resize(B_cap);
            for (int r = B_cap - 1; r >= old_cap; --r) free_blocks.push_back(r);
        }
        int r = free_blocks.back();
        free_blocks.pop_back();
        return r;
    }

    inline double edges_dl(int B0, int B1) const {
        if (!include_edges_dl || g->E == 0) return 0.0;
        if (bp_edge_prior) {
            int64_t slots = g->directed ? (2LL * B0 * B1) : (int64_t(B0) * B1);
            if (slots <= 0) return 0.0;
            return bp_lbinom_d(static_cast<double>(slots + g->E - 1),
                               static_cast<double>(g->E));
        } else {
            int64_t B = int64_t(B0) + B1;
            int64_t slots = g->directed ? (B * B) : (B * (B + 1) / 2);
            if (slots <= 0) return 0.0;
            return bp_lbinom_d(static_cast<double>(slots + g->E - 1),
                               static_cast<double>(g->E));
        }
    }

    inline double part_dl_type(int c, int Bc) const {
        int Nc = g->N_type[c];
        if (Nc == 0 || Bc == 0) return 0.0;
        return bp_math().logi(Nc) + bp_math().lbinom(Nc - 1, Bc - 1) + bp_math().lgam1(Nc);
    }

    inline double block_deg_dl(int r) const {
        if (!dc || wr[r] == 0) return 0.0;
        if (dist) {
            double s = bp_log_q()(mr_out[r], wr[r]) + bp_math().lgam1(wr[r]);
            for (const auto& kv : deg_hist_out[r]) {
                if (kv.second > 1) s -= bp_math().lgam1(kv.second);
            }
            if (g->directed) {
                s += bp_log_q()(mr_in[r], wr[r]) + bp_math().lgam1(wr[r]);
                for (const auto& kv : deg_hist_in[r]) {
                    if (kv.second > 1) s -= bp_math().lgam1(kv.second);
                }
            }
            return s;
        } else {
            if (g->directed) {
                return bp_math().lbinom(wr[r] + mr_out[r] - 1, mr_out[r]) +
                       bp_math().lbinom(wr[r] + mr_in[r] - 1, mr_in[r]);
            }
            return bp_math().lbinom(wr[r] + mr_out[r] - 1, mr_out[r]);
        }
    }

    inline double block_lik_term(int64_t nr, int64_t er_out, int64_t er_in) const {
        if (nr == 0) return 0.0;
        if (dc) {
            if (g->directed) return bp_math().lgam1(er_out) + bp_math().lgam1(er_in);
            return bp_math().lgam1(er_out);
        } else {
            int64_t etot = g->directed ? (er_out + er_in) : er_out;
            return (etot > 0) ? (static_cast<double>(etot) * bp_math().logi(nr)) : 0.0;
        }
    }

    inline double pair_entropy(const PairStat& ps) const {
        if (ps.e <= 0) return 0.0;
        double s = -bp_math().lgam1(ps.e);
        for (int m = 0; m < g->M; ++m) {
            s += bp_cov_neg_log_P(g->cov_specs[m], static_cast<double>(ps.e),
                                  ps.sw[m], ps.sw2[m]);
        }
        return s;
    }

    inline double multiset_pair_dl(int64_t na, int64_t nb, int64_t e) const {
        if (e <= 0 || na <= 0 || nb <= 0) return 0.0;
        return bp_lbinom_d(static_cast<double>(na * nb + e - 1), static_cast<double>(e));
    }

    double entropy() const {
        if (multiset_adj) {
            double S = part_dl_type(0, B_type[0]) + part_dl_type(1, B_type[1]);
            S += edges_dl(B_type[0], B_type[1]);
            for (const auto& kv : mrs) {
                if (kv.second.e <= 0) continue;
                int a = static_cast<int>(kv.first >> 32);
                int b_id = static_cast<int>(kv.first & 0xffffffffULL);
                S += multiset_pair_dl(wr[a], wr[b_id], kv.second.e);
            }
            for (int c = 0; c < 2; ++c) {
                for (int r : active_by_type[c]) {
                    S -= bp_math().lgam1(wr[r]);
                }
            }
            return S;
        }

        double S = g->edge_factor - (dc ? g->degree_factor : 0.0);
        for (int m = 0; m < g->M; ++m) S += g->cov_specs[m].const_term;

        // Pairwise edge counts & covariate likelihoods
        for (const auto& kv : mrs) {
            if (kv.second.e > 0) S += pair_entropy(kv.second);
        }

        // Per-block likelihood, partition, and degree terms
        S += part_dl_type(0, B_type[0]) + part_dl_type(1, B_type[1]);
        S += edges_dl(B_type[0], B_type[1]);

        for (int c = 0; c < 2; ++c) {
            for (int r : active_by_type[c]) {
                S += block_lik_term(wr[r], mr_out[r], mr_in[r]);
                S -= bp_math().lgam1(wr[r]); // -log(n_r!) from partition prior
                S += block_deg_dl(r);
            }
        }
        return S;
    }

    // Exact O(deg(v)) incremental entropy change for moving vertex v from r=b[v]
    // to target block s (s == -1 means moving to a new empty block of type vtype[v]).
    double move_delta(int v, int s) const {
        int r = b[v];
        int t = g->vtype[v];
        if (s == r) return 0.0;
        bool is_new = (s < 0 || wr[s] == 0);
        if (!is_new && btype[s] != t) return BP_INF;
        if (is_new && wr[r] == 1) return 0.0; // moving singleton to empty block is a no-op

        int64_t k_out = g->deg_out[v];
        int64_t k_in = g->directed ? g->deg_in[v] : 0;

        int64_t nr = wr[r], nr_new = nr - 1;
        int64_t ns = is_new ? 0 : wr[s], ns_new = ns + 1;

        if (multiset_adj) {
            double dS = (-bp_math().lgam1(nr_new) + bp_math().lgam1(nr))
                      + (-bp_math().lgam1(ns_new) + bp_math().lgam1(ns));
            int dB = (is_new ? 1 : 0) - (nr_new == 0 ? 1 : 0);
            if (dB != 0) {
                int B0 = B_type[0], B1 = B_type[1];
                int B0_new = B0 + (t == 0 ? dB : 0);
                int B1_new = B1 + (t == 1 ? dB : 0);
                dS += part_dl_type(t, B_type[t] + dB) - part_dl_type(t, B_type[t]);
                dS += edges_dl(B0_new, B1_new) - edges_dl(B0, B1);
            }
            // Collect delta edges from v per opposite-type block q (and direction)
            auto multiset_dir = [&](const std::vector<BpEdgeEntry>& adj, bool v_is_src) {
                bp_hash_map<int, int64_t> dq;
                for (const auto& e : adj) dq[b[e.nbr]] += e.mult;
                bp_hash_map<int, bool> touched;
                for (const auto& qkv : blk_nbrs[r]) touched[qkv.first] = true;
                if (!is_new) for (const auto& qkv : blk_nbrs[s]) touched[qkv.first] = true;
                for (const auto& qkv : dq) touched[qkv.first] = true;

                for (const auto& tkv : touched) {
                    int q = tkv.first;
                    int64_t wq = wr[q];
                    int64_t dv = 0;
                    auto it_d = dq.find(q);
                    if (it_d != dq.end()) dv = it_d->second;

                    uint64_t krq = (!g->directed)
                        ? (t == 0 ? bp_pair_key(r, q) : bp_pair_key(q, r))
                        : (v_is_src ? bp_pair_key(r, q) : bp_pair_key(q, r));
                    auto it_rq = mrs.find(krq);
                    int64_t erq = (it_rq != mrs.end()) ? it_rq->second.e : 0;
                    if (erq > 0 || dv > 0) {
                        dS -= multiset_pair_dl(nr, wq, erq);
                        dS += multiset_pair_dl(nr_new, wq, erq - dv);
                    }

                    int64_t esq = 0;
                    if (!is_new) {
                        uint64_t ksq = (!g->directed)
                            ? (t == 0 ? bp_pair_key(s, q) : bp_pair_key(q, s))
                            : (v_is_src ? bp_pair_key(s, q) : bp_pair_key(q, s));
                        auto it_sq = mrs.find(ksq);
                        if (it_sq != mrs.end()) esq = it_sq->second.e;
                    }
                    if (esq > 0 || dv > 0) {
                        dS -= multiset_pair_dl(ns, wq, esq);
                        dS += multiset_pair_dl(ns_new, wq, esq + dv);
                    }
                }
            };
            multiset_dir(g->out_adj[v], true);
            if (g->directed) multiset_dir(g->in_adj[v], false);
            return dS;
        }

        int64_t er_out = mr_out[r], er_out_new = er_out - k_out;
        int64_t er_in = mr_in[r], er_in_new = er_in - k_in;
        int64_t es_out = is_new ? 0 : mr_out[s], es_out_new = es_out + k_out;
        int64_t es_in = is_new ? 0 : mr_in[s], es_in_new = es_in + k_in;

        double dS = 0.0;

        // 1. Block-level likelihood + partition (-lgam1(nr))
        dS += block_lik_term(nr_new, er_out_new, er_in_new) - block_lik_term(nr, er_out, er_in);
        dS += block_lik_term(ns_new, es_out_new, es_in_new) - block_lik_term(ns, es_out, es_in);
        dS += (-bp_math().lgam1(nr_new) + bp_math().lgam1(nr));
        dS += (-bp_math().lgam1(ns_new) + bp_math().lgam1(ns));

        // 2. Partition prior & edges_dl change if B_type[t] changes
        int dB = (is_new ? 1 : 0) - (nr_new == 0 ? 1 : 0);
        if (dB != 0) {
            int B0 = B_type[0], B1 = B_type[1];
            int B0_new = B0 + (t == 0 ? dB : 0);
            int B1_new = B1 + (t == 1 ? dB : 0);
            dS += part_dl_type(t, B_type[t] + dB) - part_dl_type(t, B_type[t]);
            dS += edges_dl(B0_new, B1_new) - edges_dl(B0, B1);
        }

        // 3. Degree prior change (DC only)
        if (dc) {
            if (dist) {
                auto one_hist_delta = [&](const std::vector<bp_hash_map<int64_t, int64_t>>& hist,
                                          int64_t kv_val, int64_t er_old, int64_t er_new_v,
                                          int64_t es_old, int64_t es_new_v) -> double {
                    double d = 0.0;
                    d -= bp_log_q()(er_old, nr);
                    if (nr_new > 0) d += bp_log_q()(er_new_v, nr_new);
                    d += bp_math().lgam1(nr_new) - bp_math().lgam1(nr);
                    auto it_r = hist[r].find(kv_val);
                    int64_t c_r = (it_r != hist[r].end()) ? it_r->second : 0;
                    d += bp_math().lgam1(c_r) - bp_math().lgam1(c_r - 1);

                    if (!is_new) d -= bp_log_q()(es_old, ns);
                    d += bp_log_q()(es_new_v, ns_new);
                    d += bp_math().lgam1(ns_new) - bp_math().lgam1(ns);
                    int64_t c_s = 0;
                    if (!is_new) {
                        auto it_s = hist[s].find(kv_val);
                        if (it_s != hist[s].end()) c_s = it_s->second;
                    }
                    d += bp_math().lgam1(c_s) - bp_math().lgam1(c_s + 1);
                    return d;
                };
                dS += one_hist_delta(deg_hist_out, k_out, er_out, er_out_new, es_out, es_out_new);
                if (g->directed) {
                    dS += one_hist_delta(deg_hist_in, k_in, er_in, er_in_new, es_in, es_in_new);
                }
            } else {
                if (g->directed) {
                    dS -= bp_math().lbinom(nr + er_out - 1, er_out) + bp_math().lbinom(nr + er_in - 1, er_in);
                    if (nr_new > 0) dS += bp_math().lbinom(nr_new + er_out_new - 1, er_out_new) +
                                          bp_math().lbinom(nr_new + er_in_new - 1, er_in_new);
                    if (!is_new) dS -= bp_math().lbinom(ns + es_out - 1, es_out) + bp_math().lbinom(ns + es_in - 1, es_in);
                    dS += bp_math().lbinom(ns_new + es_out_new - 1, es_out_new) +
                          bp_math().lbinom(ns_new + es_in_new - 1, es_in_new);
                } else {
                    dS -= bp_math().lbinom(nr + er_out - 1, er_out);
                    if (nr_new > 0) dS += bp_math().lbinom(nr_new + er_out_new - 1, er_out_new);
                    if (!is_new) dS -= bp_math().lbinom(ns + es_out - 1, es_out);
                    dS += bp_math().lbinom(ns_new + es_out_new - 1, es_out_new);
                }
            }
        }

        // 4. Pairwise edge-count & covariate delta (neighbors of v all have type 1 - t!)
        // Accumulate deltas per neighbor block q (and direction if directed)
        auto accum_dir = [&](const std::vector<BpEdgeEntry>& adj, bool v_is_src) {
            bp_hash_map<int, PairStat> delta_q;
            for (const auto& e : adj) {
                int q = b[e.nbr];
                auto it = delta_q.find(q);
                if (it == delta_q.end()) it = delta_q.emplace(q, PairStat(g->M)).first;
                it->second.e += e.mult;
                for (int m = 0; m < g->M; ++m) {
                    it->second.sw[m] += g->edge_sum_w[e.w_offset + m];
                    it->second.sw2[m] += g->edge_sum_w2[e.w_offset + m];
                }
            }
            PairStat tmp(g->M);
            for (const auto& kv : delta_q) {
                int q = kv.first;
                const PairStat& dp = kv.second;
                // Key for (r, q)
                uint64_t krq = (!g->directed)
                    ? (t == 0 ? bp_pair_key(r, q) : bp_pair_key(q, r))
                    : (v_is_src ? bp_pair_key(r, q) : bp_pair_key(q, r));
                auto it_rq = mrs.find(krq);
                if (it_rq != mrs.end()) {
                    const PairStat& old_rq = it_rq->second;
                    dS -= pair_entropy(old_rq);
                    tmp.e = old_rq.e - dp.e;
                    for (int m = 0; m < g->M; ++m) {
                        tmp.sw[m] = old_rq.sw[m] - dp.sw[m];
                        tmp.sw2[m] = old_rq.sw2[m] - dp.sw2[m];
                    }
                    dS += pair_entropy(tmp);
                }
                // Key for (s, q)
                if (is_new) {
                    dS += pair_entropy(dp);
                } else {
                    uint64_t ksq = (!g->directed)
                        ? (t == 0 ? bp_pair_key(s, q) : bp_pair_key(q, s))
                        : (v_is_src ? bp_pair_key(s, q) : bp_pair_key(q, s));
                    auto it_sq = mrs.find(ksq);
                    if (it_sq != mrs.end()) {
                        const PairStat& old_sq = it_sq->second;
                        dS -= pair_entropy(old_sq);
                        tmp.e = old_sq.e + dp.e;
                        for (int m = 0; m < g->M; ++m) {
                            tmp.sw[m] = old_sq.sw[m] + dp.sw[m];
                            tmp.sw2[m] = old_sq.sw2[m] + dp.sw2[m];
                        }
                        dS += pair_entropy(tmp);
                    } else {
                        dS += pair_entropy(dp);
                    }
                }
            }
        };

        accum_dir(g->out_adj[v], true);
        if (g->directed) accum_dir(g->in_adj[v], false);

        return dS;
    }

    // Apply move of vertex v to block s (s == -1 allocates a free block).
    // Returns the actual block id s assigned.
    int move_vertex(int v, int s) {
        int r = b[v];
        int t = g->vtype[v];
        if (s == r) return r;
        if (s < 0) {
            if (wr[r] == 1) return r;
            s = pop_free_block();
            activate_block(s, t);
        } else if (wr[s] == 0) {
            // s was free: remove from free_blocks and activate
            auto fit = std::find(free_blocks.begin(), free_blocks.end(), s);
            if (fit != free_blocks.end()) free_blocks.erase(fit);
            activate_block(s, t);
        }

        int64_t k_out = g->deg_out[v];
        int64_t k_in = g->directed ? g->deg_in[v] : 0;

        auto apply_dir = [&](const std::vector<BpEdgeEntry>& adj, bool v_is_src) {
            for (const auto& e : adj) {
                int q = b[e.nbr];
                uint64_t krq = (!g->directed)
                    ? (t == 0 ? bp_pair_key(r, q) : bp_pair_key(q, r))
                    : (v_is_src ? bp_pair_key(r, q) : bp_pair_key(q, r));
                uint64_t ksq = (!g->directed)
                    ? (t == 0 ? bp_pair_key(s, q) : bp_pair_key(q, s))
                    : (v_is_src ? bp_pair_key(s, q) : bp_pair_key(q, s));

                auto it_rq = mrs.find(krq);
                if (it_rq != mrs.end()) {
                    it_rq->second.e -= e.mult;
                    for (int m = 0; m < g->M; ++m) {
                        it_rq->second.sw[m] -= g->edge_sum_w[e.w_offset + m];
                        it_rq->second.sw2[m] -= g->edge_sum_w2[e.w_offset + m];
                    }
                    if (it_rq->second.e <= 0) mrs.erase(it_rq);
                }
                auto it_sq = mrs.find(ksq);
                if (it_sq == mrs.end()) it_sq = mrs.emplace(ksq, PairStat(g->M)).first;
                it_sq->second.e += e.mult;
                for (int m = 0; m < g->M; ++m) {
                    it_sq->second.sw[m] += g->edge_sum_w[e.w_offset + m];
                    it_sq->second.sw2[m] += g->edge_sum_w2[e.w_offset + m];
                }

                // Update blk_nbrs
                auto bn_rq = blk_nbrs[r].find(q);
                if (bn_rq != blk_nbrs[r].end()) {
                    bn_rq->second -= e.mult;
                    if (bn_rq->second <= 0) blk_nbrs[r].erase(bn_rq);
                }
                auto bn_qr = blk_nbrs[q].find(r);
                if (bn_qr != blk_nbrs[q].end()) {
                    bn_qr->second -= e.mult;
                    if (bn_qr->second <= 0) blk_nbrs[q].erase(bn_qr);
                }
                blk_nbrs[s][q] += e.mult;
                blk_nbrs[q][s] += e.mult;
            }
        };

        apply_dir(g->out_adj[v], true);
        if (g->directed) apply_dir(g->in_adj[v], false);

        if (dc && dist) {
            auto it_r = deg_hist_out[r].find(k_out);
            if (it_r != deg_hist_out[r].end()) {
                it_r->second--;
                if (it_r->second <= 0) deg_hist_out[r].erase(it_r);
            }
            deg_hist_out[s][k_out]++;
            if (g->directed) {
                auto it_ri = deg_hist_in[r].find(k_in);
                if (it_ri != deg_hist_in[r].end()) {
                    it_ri->second--;
                    if (it_ri->second <= 0) deg_hist_in[r].erase(it_ri);
                }
                deg_hist_in[s][k_in]++;
            }
        }

        b[v] = s;
        wr[r]--;
        wr[s]++;
        mr_out[r] -= k_out;
        mr_out[s] += k_out;
        if (g->directed) {
            mr_in[r] -= k_in;
            mr_in[s] += k_in;
        }
        if (wr[r] == 0) deactivate_block(r);
        return s;
    }

    // Exact merge delta for merging entire block r into block s (same type t)
    double merge_delta(int r, int s) const {
        if (r == s || wr[r] == 0 || wr[s] == 0 || btype[r] != btype[s]) return BP_INF;
        int t = btype[r];
        int64_t nr = wr[r], ns = wr[s], n_new = nr + ns;
        if (multiset_adj) {
            double dS = -bp_math().lgam1(n_new) + bp_math().lgam1(nr) + bp_math().lgam1(ns);
            int B0_new = B_type[0] - (t == 0 ? 1 : 0);
            int B1_new = B_type[1] - (t == 1 ? 1 : 0);
            dS += part_dl_type(t, B_type[t] - 1) - part_dl_type(t, B_type[t]);
            dS += edges_dl(B0_new, B1_new) - edges_dl(B_type[0], B_type[1]);

            bp_hash_map<int, bool> touched;
            for (const auto& qkv : blk_nbrs[r]) touched[qkv.first] = true;
            for (const auto& qkv : blk_nbrs[s]) touched[qkv.first] = true;

            auto do_multiset = [&](int q, uint64_t krq, uint64_t ksq) {
                int64_t wq = wr[q];
                auto it_rq = mrs.find(krq);
                auto it_sq = mrs.find(ksq);
                int64_t erq = (it_rq != mrs.end()) ? it_rq->second.e : 0;
                int64_t esq = (it_sq != mrs.end()) ? it_sq->second.e : 0;
                if (erq > 0 || esq > 0) {
                    dS -= multiset_pair_dl(nr, wq, erq) + multiset_pair_dl(ns, wq, esq);
                    dS += multiset_pair_dl(n_new, wq, erq + esq);
                }
            };
            for (const auto& tkv : touched) {
                int q = tkv.first;
                if (!g->directed) {
                    do_multiset(q, t == 0 ? bp_pair_key(r, q) : bp_pair_key(q, r),
                                   t == 0 ? bp_pair_key(s, q) : bp_pair_key(q, s));
                } else {
                    do_multiset(q, bp_pair_key(r, q), bp_pair_key(s, q));
                    do_multiset(q, bp_pair_key(q, r), bp_pair_key(q, s));
                }
            }
            return dS;
        }

        int64_t er_out = mr_out[r], es_out = mr_out[s], e_out_new = er_out + es_out;
        int64_t er_in = mr_in[r], es_in = mr_in[s], e_in_new = er_in + es_in;

        double dS = 0.0;
        dS += block_lik_term(n_new, e_out_new, e_in_new)
              - block_lik_term(nr, er_out, er_in)
              - block_lik_term(ns, es_out, es_in);
        dS += -bp_math().lgam1(n_new) + bp_math().lgam1(nr) + bp_math().lgam1(ns);

        int B0_new = B_type[0] - (t == 0 ? 1 : 0);
        int B1_new = B_type[1] - (t == 1 ? 1 : 0);
        dS += part_dl_type(t, B_type[t] - 1) - part_dl_type(t, B_type[t]);
        dS += edges_dl(B0_new, B1_new) - edges_dl(B_type[0], B_type[1]);

        if (dc) {
            if (dist) {
                dS -= block_deg_dl(r) + block_deg_dl(s);
                auto merge_hist_dl = [&](const std::vector<bp_hash_map<int64_t, int64_t>>& hist,
                                         int64_t e_new_v) -> double {
                    double sn = bp_log_q()(e_new_v, n_new) + bp_math().lgam1(n_new);
                    const auto& h_small = (hist[r].size() <= hist[s].size()) ? hist[r] : hist[s];
                    const auto& h_large = (hist[r].size() <= hist[s].size()) ? hist[s] : hist[r];
                    for (const auto& kv : h_large) {
                        auto it = h_small.find(kv.first);
                        int64_t cnt = kv.second + (it != h_small.end() ? it->second : 0);
                        if (cnt > 1) sn -= bp_math().lgam1(cnt);
                    }
                    for (const auto& kv : h_small) {
                        if (h_large.find(kv.first) == h_large.end() && kv.second > 1) {
                            sn -= bp_math().lgam1(kv.second);
                        }
                    }
                    return sn;
                };
                dS += merge_hist_dl(deg_hist_out, e_out_new);
                if (g->directed) dS += merge_hist_dl(deg_hist_in, e_in_new);
            } else {
                dS -= block_deg_dl(r) + block_deg_dl(s);
                if (g->directed) {
                    dS += bp_math().lbinom(n_new + e_out_new - 1, e_out_new) +
                          bp_math().lbinom(n_new + e_in_new - 1, e_in_new);
                } else {
                    dS += bp_math().lbinom(n_new + e_out_new - 1, e_out_new);
                }
            }
        }

        // Pairwise terms: only neighbor blocks q of r are affected!
        PairStat tmp(g->M);
        for (const auto& qkv : blk_nbrs[r]) {
            int q = qkv.first;
            auto do_pair = [&](uint64_t krq, uint64_t ksq) {
                auto it_rq = mrs.find(krq);
                if (it_rq == mrs.end()) return;
                dS -= pair_entropy(it_rq->second);
                auto it_sq = mrs.find(ksq);
                if (it_sq != mrs.end()) {
                    dS -= pair_entropy(it_sq->second);
                    tmp.e = it_rq->second.e + it_sq->second.e;
                    for (int m = 0; m < g->M; ++m) {
                        tmp.sw[m] = it_rq->second.sw[m] + it_sq->second.sw[m];
                        tmp.sw2[m] = it_rq->second.sw2[m] + it_sq->second.sw2[m];
                    }
                    dS += pair_entropy(tmp);
                } else {
                    dS += pair_entropy(it_rq->second);
                }
            };
            if (!g->directed) {
                uint64_t krq = (t == 0) ? bp_pair_key(r, q) : bp_pair_key(q, r);
                uint64_t ksq = (t == 0) ? bp_pair_key(s, q) : bp_pair_key(q, s);
                do_pair(krq, ksq);
            } else {
                do_pair(bp_pair_key(r, q), bp_pair_key(s, q));
                do_pair(bp_pair_key(q, r), bp_pair_key(q, s));
            }
        }
        return dS;
    }

    // Merge all vertices of block r into block s (same type).
    void merge_blocks(int r, int s, const std::vector<std::vector<int>>& blk_verts) {
        for (int v : blk_verts[r]) {
            move_vertex(v, s);
        }
    }

    // Fast 2-hop candidate block proposal for vertex v (same type t = vtype[v]).
    // Returns candidate block s in active_by_type[t], or -1 for new empty block.
    int propose_block(int v, double c_prop, double d_empty, BpRng& rng,
                      int B_max_t) const {
        int t = g->vtype[v];
        const auto& act = active_by_type[t];
        int Bt = static_cast<int>(act.size());
        if (Bt == 0) return -1;

        if (d_empty > 0.0 && Bt < B_max_t && rng.unif() < d_empty) {
            return -1;
        }

        // 2-hop proposal via a random neighbor u -> neighbor's block q -> neighbor block s of q
        int64_t deg_v = g->directed ? (g->deg_out[v] + g->deg_in[v]) : g->deg_out[v];
        if (deg_v > 0 && (c_prop == 0.0 || rng.unif() > c_prop / (c_prop + static_cast<double>(deg_v)))) {
            // Pick a random incident edge of v
            int64_t pick = static_cast<int64_t>(rng.index(static_cast<size_t>(deg_v)));
            int u = -1;
            int64_t acc = 0;
            for (const auto& e : g->out_adj[v]) {
                acc += e.mult;
                if (pick < acc) { u = e.nbr; break; }
            }
            if (u < 0 && g->directed) {
                for (const auto& e : g->in_adj[v]) {
                    acc += e.mult;
                    if (pick < acc) { u = e.nbr; break; }
                }
            }
            if (u >= 0) {
                int q = b[u];
                int64_t eq = g->directed ? (mr_out[q] + mr_in[q]) : mr_out[q];
                if (eq > 0 && rng.unif() > c_prop / (c_prop + static_cast<double>(eq))) {
                    int64_t epick = static_cast<int64_t>(rng.index(static_cast<size_t>(eq)));
                    int64_t eacc = 0;
                    for (const auto& kv : blk_nbrs[q]) {
                        eacc += kv.second;
                        if (epick < eacc) return kv.first;
                    }
                }
            }
        }
        return act[rng.index(static_cast<size_t>(Bt))];
    }

    // Exact log proposal probability log P(s | v, state) for uniform-in-type + empty
    // proposal (used for exact Metropolis-Hastings detailed balance in finite-T MCMC).
    double uniform_proposal_lprob(int v, int s, double d_empty,
                                  int B_min_t, int B_max_t) const {
        int t = g->vtype[v];
        int Bt = B_type[t];
        bool is_new = (s < 0 || wr[s] == 0);
        bool can_new = (d_empty > 0.0 && Bt < B_max_t && wr[b[v]] > 1);
        int n_exist = Bt - 1; // excluding current block b[v]
        if (is_new) {
            if (!can_new) return -BP_INF;
            return std::log(d_empty);
        }
        if (n_exist <= 0) return -BP_INF;
        double p_exist = can_new ? (1.0 - d_empty) : 1.0;
        return std::log(p_exist) - std::log(static_cast<double>(n_exist));
    }

    // Relabel active blocks consecutively: type 0 -> 1..B0, type 1 -> (B0+1)..(B0+B1)
    Rcpp::IntegerVector canonical_blocks() const {
        std::vector<int> map_id(B_cap, 0);
        int next_id = 1;
        for (int c = 0; c < 2; ++c) {
            for (int r : active_by_type[c]) {
                map_id[r] = next_id++;
            }
        }
        Rcpp::IntegerVector out(g->N);
        for (int v = 0; v < g->N; ++v) out[v] = map_id[b[v]];
        return out;
    }

    // One single-node sweep over the existing blocks, in the order of
    // `verts`, as graph-tool's Multilevel::mh_sweep: proposals follow the
    // edges (c = 0), no block is created, and a block is emptied only while
    // the total number of blocks stays at or above B_tot_min and its side at
    // or above its own minimum. A move that lowers the description length is
    // made; one that raises it by dS is made with probability exp(-beta * dS)
    // (never at beta = inf). Returns the change in description length.
    double level_sweep(BpRng& rng, const std::vector<int>& verts,
                       int B_tot_min, int B0_min, int B1_min,
                       double beta = BP_INF) {
        double S = 0.0;
        for (int v : verts) {
            int r = b[v];
            int t = g->vtype[v];
            if (B_type[t] <= 1) continue;
            int s = propose_block(v, 0.0, 0.0, rng, B_type[t]);
            if (s < 0 || s == r) continue;
            if (wr[r] == 1) {
                int Bmin_t = (t == 0) ? B0_min : B1_min;
                if (B_type[t] <= Bmin_t || B_type[0] + B_type[1] <= B_tot_min) continue;
            }
            double dS = move_delta(v, s);
            if (dS < 0.0 ||
                (std::isfinite(beta) && std::isfinite(dS) && rng.unif() < std::exp(-beta * dS))) {
                move_vertex(v, s);
                S += dS;
            }
        }
        return S;
    }

    // Merge sweep over both sides, as graph-tool's Multilevel::merge_sweep.
    // Every block draws `niter` candidate partners through its own vertices
    // (random partners of its side if that finds none) and keeps the best.
    // The best merges are then made in order of cost, each cost computed
    // again just before the merge, until B0 + B1 reaches B_target. Blocks of
    // a side that is not `allowed`, or is at its minimum `lo`, are left alone.
    // With `strict`, the merges stop at the first one that would raise the
    // description length. Returns the number of merges made.
    int merge_sweep_levels(int B_target, const int* lo, const bool* allowed,
                           int niter, BpRng& rng, bool strict = false) {
        if (B_type[0] + B_type[1] <= B_target) return 0;
        std::vector<int> rlist;
        for (int c = 0; c < 2; ++c) {
            if (!allowed[c] || B_type[c] <= lo[c] || B_type[c] < 2) continue;
            rlist.insert(rlist.end(), active_by_type[c].begin(), active_by_type[c].end());
        }
        if (rlist.empty()) return 0;

        std::vector<std::vector<int>> blk_verts(B_cap);
        for (int v = 0; v < g->N; ++v) {
            if (allowed[g->vtype[v]]) blk_verts[b[v]].push_back(v);
        }

        // Candidates are drawn serially, so results do not depend on threads
        size_t R = rlist.size();
        std::vector<std::vector<int>> cands(R);
        for (size_t i = 0; i < R; ++i) {
            int r = rlist[i];
            auto& cs = cands[i];
            const auto& vs = blk_verts[r];
            auto add = [&](int s) {
                if (s < 0 || s == r) return;
                if (std::find(cs.begin(), cs.end(), s) == cs.end()) cs.push_back(s);
            };
            for (int k = 0; k < niter; ++k) {
                int v = vs[rng.index(vs.size())];
                add(propose_block(v, 0.0, 0.0, rng, 0));
            }
            if (cs.empty()) {
                const auto& act = active_by_type[btype[r]];
                for (int k = 0; k < niter; ++k) add(act[rng.index(act.size())]);
            }
        }

        std::vector<int> best_s(R, -1);
        std::vector<double> best_dS(R, BP_INF);
        rgt_parallel::parallel_for(R, rgt_parallel::get_num_threads(),
                                   [&](int /*tid*/, size_t lo_i, size_t hi_i) {
            for (size_t i = lo_i; i < hi_i; ++i) {
                for (int s : cands[i]) {
                    double dS = merge_delta(rlist[i], s);
                    if (dS < best_dS[i]) {
                        best_dS[i] = dS;
                        best_s[i] = s;
                    }
                }
            }
        });

        std::vector<std::pair<int, int>> pairs;
        std::vector<double> dS;
        for (size_t i = 0; i < R; ++i) {
            if (best_s[i] < 0 || !std::isfinite(best_dS[i])) continue;
            pairs.emplace_back(rlist[i], best_s[i]);
            dS.push_back(best_dS[i]);
        }
        auto cmp = [&](size_t i, size_t j) { return dS[i] > dS[j]; };
        std::priority_queue<size_t, std::vector<size_t>, decltype(cmp)> queue(cmp);
        std::vector<size_t> pis(pairs.size());
        std::iota(pis.begin(), pis.end(), 0);
        rng.shuffle(pis);
        for (size_t i : pis) queue.push(i);

        std::vector<int> root(B_cap, -1);
        auto resolve = [&](int x) {
            while (root[x] != -1) x = root[x];
            return x;
        };

        int merged = 0;
        while (B_type[0] + B_type[1] > B_target && !queue.empty()) {
            size_t i = queue.top();
            queue.pop();
            int r = resolve(pairs[i].first);
            int s = resolve(pairs[i].second);
            if (r == s) continue;
            if (B_type[btype[r]] <= lo[btype[r]]) continue;
            double ndS = merge_delta(r, s);
            if (!std::isfinite(ndS)) continue;
            if (!queue.empty() && ndS > dS[queue.top()]) {
                dS[i] = ndS;
                pairs[i] = {r, s};
                queue.push(i);
                continue;
            }
            if (strict && ndS > 0.0) break;
            // Merge the smaller block into the larger to move fewer vertices
            if (blk_verts[r].size() > blk_verts[s].size()) std::swap(r, s);
            merge_blocks(r, s, blk_verts);
            blk_verts[s].insert(blk_verts[s].end(), blk_verts[r].begin(), blk_verts[r].end());
            blk_verts[r].clear();
            root[r] = s;
            merged++;
        }
        return merged;
    }

    // Finite-temperature Metropolis-Hastings sweep (single-node + optional merge-split)
    void mcmc_sweep(double beta, double d_empty, bool multiflip,
                    int B0_min, int B0_max, int B1_min, int B1_max,
                    BpRng& rng, int& n_attempts, int& n_accepted,
                    int gibbs_sweeps = 10) {
        std::vector<int> verts(g->N);
        std::iota(verts.begin(), verts.end(), 0);
        rng.shuffle(verts);

        for (int v : verts) {
            int r = b[v];
            int t = g->vtype[v];
            int Bmin_t = (t == 0) ? B0_min : B1_min;
            int Bmax_t = (t == 0) ? B0_max : B1_max;
            int Bt = B_type[t];

            bool can_new = (d_empty > 0.0 && Bt < Bmax_t && wr[r] > 1);
            int n_exist = Bt - 1;
            if (!can_new && n_exist <= 0) continue;

            int s;
            if (can_new && rng.unif() < d_empty) {
                s = -1;
            } else {
                if (n_exist <= 0) continue;
                int idx = static_cast<int>(rng.index(static_cast<size_t>(n_exist)));
                const auto& act = active_by_type[t];
                s = act[idx];
                if (s == r) s = act[n_exist];
            }

            if (wr[r] == 1 && Bt <= Bmin_t) continue;

            n_attempts++;
            double dS = move_delta(v, s);
            double lp_fwd = uniform_proposal_lprob(v, s, d_empty, Bmin_t, Bmax_t);

            // Reverse proposal probability after hypothetical move
            int Bt_after = Bt + (s < 0 ? 1 : 0) - (wr[r] == 1 ? 1 : 0);
            int wr_s_after = (s < 0 ? 1 : wr[s] + 1);
            bool rev_is_new = (wr[r] == 1);
            bool rev_can_new = (d_empty > 0.0 && Bt_after < Bmax_t && wr_s_after > 1);
            int rev_n_exist = Bt_after - 1;
            double lp_rev;
            if (rev_is_new) {
                lp_rev = rev_can_new ? std::log(d_empty) : -BP_INF;
            } else {
                double p_exist = rev_can_new ? (1.0 - d_empty) : 1.0;
                lp_rev = (rev_n_exist > 0) ? (std::log(p_exist) - std::log(static_cast<double>(rev_n_exist))) : -BP_INF;
            }

            double log_acc;
            if (std::isinf(beta)) {
                // greedy: a move that does not shorten the description is
                // never made (a finite value here would be read as a log
                // probability and accepted at random)
                log_acc = (dS < -1e-12) ? 0.0 : -BP_INF;
            } else {
                log_acc = -beta * dS + (lp_rev - lp_fwd);
            }

            if (log_acc >= 0.0 || (std::isfinite(log_acc) && std::log(rng.unif()) < log_acc)) {
                move_vertex(v, s);
                n_accepted++;
            }
        }

        // Merge, split and merge-split proposals within each type
        if (multiflip) {
            for (int c = 0; c < 2; ++c) {
                int Bmin_c = (c == 0) ? B0_min : B1_min;
                int Bmax_c = (c == 0) ? B0_max : B1_max;
                // A split is reversed by a merge, so the two are drawn with
                // equal probability whatever the state; an attempt that
                // cannot be made in this state counts as rejected.
                for (int k = 0; k < 3; ++k) {
                    ++n_attempts;
                    size_t kind = rng.index(3);
                    if (kind == 0) n_accepted += split_move(c, beta, Bmax_c, gibbs_sweeps, rng);
                    else if (kind == 1) n_accepted += merge_move(c, beta, Bmin_c, gibbs_sweeps, rng);
                    else n_accepted += mergesplit_move(c, beta, gibbs_sweeps, rng);
                }
            }
        }
    }

private:
    // -----------------------------------------------------------------------
    // Merge and split moves, after graph-tool's MergeSplit (loops/merge_split.hh).
    //
    // A split of a set of vertices into two blocks is proposed in three
    // steps. A stage places the vertices from scratch (at random, or one by
    // one with probability proportional to exp(-beta * dS): graph-tool's
    // random and scatter stages). `gibbs_sweeps - 1` Gibbs sweeps between the
    // two blocks follow, the first half at beta = 1. That gives the launch
    // state, which depends on the set of vertices only, not on how they were
    // divided before. One more Gibbs sweep from the launch state gives the
    // proposal, and its probability is the proposal probability. The reverse
    // probability of a merge is the probability that this last sweep, from a
    // launch state drawn the same way, recreates the two merged blocks: the
    // sweep is replayed with every outcome forced.
    //
    // A vertex alone in its block stays there, so both blocks stay occupied.
    // Block ids are not stable (an emptied block is freed), so a division is
    // held as one flag per vertex, and the two divisions that differ by
    // swapping the blocks count as the same proposal.
    //
    // Not ported: the coalesce stage, and the choice of the merge partner
    // through the edges (pairs of blocks are chosen uniformly here).

    double _ms_acc = 0.0;  // description length change since the move started

    static double lse(double a, double b) {
        if (a == -BP_INF) return b;
        if (b == -BP_INF) return a;
        double m = std::max(a, b);
        return m + std::log(std::exp(a - m) + std::exp(b - m));
    }

    int ms_apply(int v, int s) {
        if (s >= 0 && b[v] == s) return s;
        _ms_acc += move_delta(v, s);
        return move_vertex(v, s);
    }

    std::vector<int> ms_members(int r) const {
        std::vector<int> out;
        for (int v = 0; v < g->N; ++v) if (b[v] == r) out.push_back(v);
        return out;
    }

    void ms_all_to(const std::vector<int>& vs, int r1) {
        for (int v : vs) ms_apply(v, r1);
    }

    // Puts the vertices with `second` set in one new block and the others in
    // r1. Both sides must be non-empty. Returns the new block.
    int ms_set(const std::vector<int>& vs, const std::vector<char>& second, int r1) {
        ms_all_to(vs, r1);
        int r2 = -1;
        for (size_t i = 0; i < vs.size(); ++i) {
            if (second[i]) r2 = ms_apply(vs[i], r2);
        }
        return r2;
    }

    // One Gibbs step of v between r1 and r2. With target < 0 the block is
    // sampled; otherwise v is put in block `target`. Returns the log
    // probability of the outcome (0 at beta = inf, where the better block is
    // taken).
    double ms_gibbs(int v, int r1, int r2, double beta, int target, BpRng& rng) {
        int cur = b[v];
        int other = (cur == r1) ? r2 : r1;
        if (wr[cur] == 1) return (target == other) ? -BP_INF : 0.0;
        double dS = move_delta(v, other);
        if (std::isinf(beta)) {
            if (target < 0 ? (dS < 0.0) : (target == other)) {
                _ms_acc += dS;
                move_vertex(v, other);
            }
            return 0.0;
        }
        double x = -beta * dS;  // log odds of the other block
        double lp_other = (x > 0) ? -std::log1p(std::exp(-x)) : x - std::log1p(std::exp(x));
        double lp_cur = (x > 0) ? -x - std::log1p(std::exp(-x)) : -std::log1p(std::exp(x));
        bool go = (target < 0) ? (rng.unif() < std::exp(lp_other)) : (target == other);
        if (go) {
            if (!std::isfinite(dS)) return -BP_INF;
            _ms_acc += dS;
            move_vertex(v, other);
            return lp_other;
        }
        return lp_cur;
    }

    // Launch state for a division of vs, all of which are in r1 (at least two
    // vertices). Shuffles vs, which fixes the order of the sweeps. Returns
    // the second block and sets `launch` to the division.
    int ms_launch(std::vector<int>& vs, int r1, double beta, int gibbs_sweeps,
                  std::vector<char>& launch, BpRng& rng) {
        rng.shuffle(vs);
        size_t n = vs.size();
        // the first vertex stays in r1 and the second opens the other block
        int r2 = ms_apply(vs[1], -1);
        if (n > 2) {
            if (rng.unif() < 0.5) {
                // random stage
                for (size_t i = 2; i < n; ++i)
                    if (rng.unif() < 0.5) ms_apply(vs[i], r2);
            } else {
                // scatter stage: from a block of their own, the other
                // vertices go to r1 or r2 one by one
                int t = ms_apply(vs[2], -1);
                for (size_t i = 3; i < n; ++i) ms_apply(vs[i], t);
                double bs = std::isinf(beta) ? beta : std::min(beta, 1.0);
                for (size_t i = 2; i < n; ++i) {
                    double d1 = move_delta(vs[i], r1);
                    double d2 = move_delta(vs[i], r2);
                    bool to2;
                    if (std::isinf(bs)) {
                        to2 = d2 < d1;
                    } else {
                        double x = -bs * (d2 - d1);
                        double p2 = (x > 0) ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
                        to2 = rng.unif() < p2;
                    }
                    ms_apply(vs[i], to2 ? r2 : r1);
                }
            }
            for (int sw = 1; sw < gibbs_sweeps; ++sw) {
                double bsw = (!std::isinf(beta) && sw <= (gibbs_sweeps - 1) / 2) ? 1.0 : beta;
                for (int v : vs) ms_gibbs(v, r1, r2, bsw, -1, rng);
            }
        }
        launch.resize(n);
        for (size_t i = 0; i < n; ++i) launch[i] = (b[vs[i]] == r2);
        return r2;
    }

    // The last sweep, sampled: sets `prop` and returns its log probability.
    double ms_scan_sample(const std::vector<int>& vs, int r1, int r2, double beta,
                          std::vector<char>& prop, BpRng& rng) {
        double lp = 0.0;
        prop.resize(vs.size());
        for (size_t i = 0; i < vs.size(); ++i) {
            lp += ms_gibbs(vs[i], r1, r2, beta, -1, rng);
            prop[i] = (b[vs[i]] == r2);
        }
        return lp;
    }

    // Log probability that the last sweep, from the launch state, gives the
    // division `target` (or its swap, with flip). Leaves the state anywhere.
    double ms_scan_prob(const std::vector<int>& vs, const std::vector<char>& launch,
                        const std::vector<char>& target, bool flip, int r1,
                        double beta, BpRng& rng) {
        int r2 = ms_set(vs, launch, r1);
        double lp = 0.0;
        for (size_t i = 0; i < vs.size(); ++i) {
            bool sec = flip ? !target[i] : target[i];
            lp += ms_gibbs(vs[i], r1, r2, beta, sec ? r2 : r1, rng);
            if (lp == -BP_INF) break;
        }
        return lp;
    }

    static bool ms_accept(double log_a, BpRng& rng) {
        if (std::isnan(log_a)) return false;
        return log_a >= 0.0 || std::log(rng.unif()) < log_a;
    }

    int ms_random_block(int c, BpRng& rng) const {
        const auto& act = active_by_type[c];
        return act[rng.index(act.size())];
    }

    // Two distinct blocks of type c, every unordered pair equally likely
    std::pair<int, int> ms_random_pair(int c, BpRng& rng) const {
        const auto& act = active_by_type[c];
        size_t i = rng.index(act.size());
        size_t j = rng.index(act.size() - 1);
        if (j >= i) ++j;
        return {act[i], act[j]};
    }

    int split_move(int c, double beta, int Bmax_c, int gibbs_sweeps, BpRng& rng) {
        int Bc = B_type[c];
        if (Bc < 1 || Bc >= Bmax_c) return 0;
        int r1 = ms_random_block(c, rng);
        if (wr[r1] < 2) return 0;
        std::vector<int> vs = ms_members(r1);
        _ms_acc = 0.0;
        std::vector<char> launch, prop;
        int r2 = ms_launch(vs, r1, beta, gibbs_sweeps, launch, rng);
        double lp_z = ms_scan_sample(vs, r1, r2, beta, prop, rng);
        double dS = _ms_acc;
        bool accept;
        if (std::isinf(beta)) {
            accept = dS < -1e-12;
        } else {
            double lp_zbar = ms_scan_prob(vs, launch, prop, true, r1, beta, rng);
            double lp_fwd = -bp_math().logi(Bc) + lse(lp_z, lp_zbar);
            double lp_rev = -bp_math().lbinom(Bc + 1, 2);
            accept = ms_accept(-beta * dS + lp_rev - lp_fwd, rng);
        }
        if (accept) {
            if (!std::isinf(beta)) ms_set(vs, prop, r1);
            return 1;
        }
        ms_all_to(vs, r1);
        return 0;
    }

    int merge_move(int c, double beta, int Bmin_c, int gibbs_sweeps, BpRng& rng) {
        int Bc = B_type[c];
        if (Bc < 2 || Bc <= Bmin_c) return 0;
        auto [r1, r2] = ms_random_pair(c, rng);
        std::vector<int> vs = ms_members(r1);
        size_t n1 = vs.size();
        for (int v : ms_members(r2)) vs.push_back(v);
        std::vector<int> first(vs.begin(), vs.begin() + n1);
        _ms_acc = 0.0;
        ms_all_to(vs, r1);
        double dS = _ms_acc;
        bool accept;
        if (std::isinf(beta)) {
            accept = dS < -1e-12;
        } else {
            std::vector<char> launch, orig(vs.size());
            ms_launch(vs, r1, beta, gibbs_sweeps, launch, rng);
            for (size_t i = 0; i < vs.size(); ++i)
                orig[i] = std::find(first.begin(), first.end(), vs[i]) == first.end();
            double lp_z = ms_scan_prob(vs, launch, orig, false, r1, beta, rng);
            double lp_zbar = ms_scan_prob(vs, launch, orig, true, r1, beta, rng);
            double lp_rev = -bp_math().logi(Bc - 1) + lse(lp_z, lp_zbar);
            double lp_fwd = -bp_math().lbinom(Bc, 2);
            accept = ms_accept(-beta * dS + lp_rev - lp_fwd, rng);
            if (accept) ms_all_to(vs, r1);
            else ms_set(vs, orig, r1);
            return accept ? 1 : 0;
        }
        if (!accept) {
            std::vector<char> orig(vs.size());
            for (size_t i = 0; i < vs.size(); ++i) orig[i] = (i >= n1);
            ms_set(vs, orig, r1);
        }
        return accept ? 1 : 0;
    }

    int mergesplit_move(int c, double beta, int gibbs_sweeps, BpRng& rng) {
        int Bc = B_type[c];
        if (Bc < 2) return 0;
        auto [r1, r2] = ms_random_pair(c, rng);
        std::vector<int> vs = ms_members(r1);
        size_t n1 = vs.size();
        for (int v : ms_members(r2)) vs.push_back(v);
        std::vector<int> first(vs.begin(), vs.begin() + n1);
        _ms_acc = 0.0;
        ms_all_to(vs, r1);
        std::vector<char> launch, prop, orig(vs.size());
        int r2n = ms_launch(vs, r1, beta, gibbs_sweeps, launch, rng);
        for (size_t i = 0; i < vs.size(); ++i)
            orig[i] = std::find(first.begin(), first.end(), vs[i]) == first.end();
        double lp_prop = ms_scan_sample(vs, r1, r2n, beta, prop, rng);
        double dS = _ms_acc;
        bool accept;
        if (std::isinf(beta)) {
            accept = dS < -1e-12;
            if (!accept) ms_set(vs, orig, r1);
            return accept ? 1 : 0;
        }
        lp_prop = lse(lp_prop, ms_scan_prob(vs, launch, prop, true, r1, beta, rng));
        double lp_orig = lse(ms_scan_prob(vs, launch, orig, false, r1, beta, rng),
                             ms_scan_prob(vs, launch, orig, true, r1, beta, rng));
        // the pair is chosen with the same probability before and after
        accept = ms_accept(-beta * dS + lp_orig - lp_prop, rng);
        ms_set(vs, accept ? prop : orig, r1);
        return accept ? 1 : 0;
    }
};

// Build upper-level bipartite block multigraph from a lower-level state
BpGraphData build_upper_bp_graph(const BipartiteBlockState& lower) {
    BpGraphData u;
    int B0 = lower.B_type[0];
    int B1 = lower.B_type[1];
    u.N = B0 + B1;
    u.N_type[0] = B0;
    u.N_type[1] = B1;
    u.directed = lower.g->directed;
    u.vtype.resize(u.N);
    std::vector<int> old_to_new(lower.B_cap, -1);
    int idx = 0;
    for (int r : lower.active_by_type[0]) {
        u.vtype[idx] = 0;
        old_to_new[r] = idx++;
    }
    for (int r : lower.active_by_type[1]) {
        u.vtype[idx] = 1;
        old_to_new[r] = idx++;
    }

    u.deg_out.assign(u.N, 0);
    u.deg_in.assign(u.N, 0);
    u.out_adj.resize(u.N);
    if (u.directed) u.in_adj.resize(u.N);

    for (const auto& kv : lower.mrs) {
        if (kv.second.e <= 0) continue;
        int r_old = static_cast<int>(kv.first >> 32);
        int s_old = static_cast<int>(kv.first & 0xffffffffULL);
        int r = old_to_new[r_old];
        int s = old_to_new[s_old];
        int64_t mult = kv.second.e;
        u.E += mult;
        u.edge_factor += bp_math().lgam1(mult);
        u.out_adj[r].push_back({s, mult, -1});
        if (u.directed) {
            u.in_adj[s].push_back({r, mult, -1});
            u.deg_out[r] += mult;
            u.deg_in[s] += mult;
        } else {
            u.out_adj[s].push_back({r, mult, -1});
            u.deg_out[r] += mult;
            u.deg_out[s] += mult;
        }
    }
    return u;
}

} // namespace

// ===========================================================================
// Exported Rcpp entry points
// ===========================================================================

// ---------------------------------------------------------------------------
// Multilevel search for the number of blocks, following graph-tool's
// Multilevel::stage_multilevel (inference/loops/multilevel.hh, 4.2).
//
// From the starting partition, blocks are merged level by level: each level
// has round(B * r) blocks, reached by merge sweeps and followed by up to
// `mh_sweeps` single-node sweeps that keep the number of blocks. The partition of every
// level is kept, and the number of blocks is found by a bisection search over
// B = B0 + B1 that can return to any level it has visited.
//
// Differences from graph-tool, which has one block count for all vertices:
//   - each side has its own range. A side above its maximum is merged down to
//     it first, alone, and no merge takes a side below its minimum;
//   - the costs of the merges are computed again before each merge, which
//     graph-tool does only with parallel_merge = False (not its default);
//   - the sweeps from singletons propose blocks as all other sweeps do, in
//     proportion to the edges between blocks, where graph-tool takes a
//     cheaper proposal there (a neighbour of a member of a neighbour's block).

struct BpSearchParams {
    double r = 0.9;
    int merge_sweeps = 10;
    int mh_sweeps = 10;
    double init_r = 0.99;
    int init_min_iter = 8;
    int init_min_iter_beta = 4;
    double init_beta = 1.0;
    double epsilon = 1e-3;
};

struct BpSearchResult {
    std::vector<int> b;
    double S = BP_INF;
};

template <class MakeState>
BpSearchResult bp_multilevel_search(const std::vector<int>& init_b,
                                    MakeState&& make_state,
                                    int B0_min, int B0_max, int B1_min, int B1_max,
                                    bool init_sweeps,
                                    const BpSearchParams& p, BpRng& rng) {
    std::unique_ptr<BipartiteBlockState> st = make_state(init_b);
    const int lo[2] = {B0_min, B1_min};
    const int hi[2] = {B0_max, B1_max};
    const bool both[2] = {true, true};
    const double r = std::min(0.99, std::max(0.05, p.r));

    BpSearchResult out;
    out.b = st->b;
    if (st->B_type[0] < lo[0] || st->B_type[1] < lo[1]) return out;

    std::vector<int> verts(st->g->N);
    std::iota(verts.begin(), verts.end(), 0);
    rng.shuffle(verts);
    auto total = [&]() { return st->B_type[0] + st->B_type[1]; };
    auto next_B = [&](int B, int floor_B) {
        int nb = std::min(B - 1, static_cast<int>(std::lround(B * r)));
        return std::max(nb, floor_B);
    };
    // Merge until the total is B_next. False if no merge is possible.
    auto merge_to = [&](int B_next, const int* lo_, const bool* allowed) {
        int stall = 0;
        while (total() > B_next) {
            if (st->merge_sweep_levels(B_next, lo_, allowed, p.merge_sweeps, rng) == 0) {
                if (++stall >= 3) return false;
            } else {
                stall = 0;
            }
        }
        return true;
    };
    auto sweeps = [&](int B_tot_min, int lo0, int lo1) {
        for (int i = 0; i < p.mh_sweeps; ++i) {
            double dS = st->level_sweep(rng, verts, B_tot_min, lo0, lo1);
            if (std::abs(dS) < 1e-8) break;
        }
    };

    // Single-node sweeps from the starting partition, the first ones at
    // init_beta, until the number of blocks stops falling. Faster than
    // merging from one block per vertex.
    if (init_sweeps && r < 1.0) {
        int i = 0;
        int B_prev;
        do {
            Rcpp::checkUserInterrupt();
            B_prev = total();
            st->level_sweep(rng, verts, lo[0] + lo[1], lo[0], lo[1],
                            i < p.init_min_iter_beta ? p.init_beta : BP_INF);
            ++i;
        } while ((i < p.init_min_iter ||
                  static_cast<double>(total()) / B_prev < p.init_r) &&
                 total() > lo[0] + lo[1]);
    }

    // A side above its maximum comes down to it first, alone
    for (int c = 0; c < 2; ++c) {
        bool allowed[2] = {c == 0, c == 1};
        while (st->B_type[c] > hi[c]) {
            Rcpp::checkUserInterrupt();
            int other = st->B_type[1 - c];
            int Bc_next = next_B(st->B_type[c], hi[c]);
            if (!merge_to(Bc_next + other, lo, allowed)) return out;
            sweeps(total(), lo[0], lo[1]);
        }
    }

    struct Level {
        double S;
        std::vector<int> b;
    };
    std::map<int, Level> cache;
    int cur_key = -1;
    auto put_cache = [&]() {
        int B = total();
        if (cache.find(B) == cache.end()) cache[B] = Level{st->entropy(), st->b};
        cur_key = B;
    };
    put_cache();

    const int B_min = lo[0] + lo[1];
    const int B_max = total();

    // Description length at B blocks: from the nearest level above, merge
    // and sweep down, keeping every level passed on the way
    auto get_S = [&](int B) {
        auto it = cache.lower_bound(B);
        if (it->first == B) return it->second.S;
        if (cur_key != it->first) {
            st = make_state(it->second.b);
            cur_key = it->first;
        }
        while (total() > B) {
            Rcpp::checkUserInterrupt();
            if (!merge_to(next_B(total(), B), lo, both)) return BP_INF;
            sweeps(total(), lo[0], lo[1]);
            put_cache();
        }
        return cache[B].S;
    };

    auto random_mid = [&](int a, int b) {
        if (a == b || b - a < 2) return a;
        return a + 1 + static_cast<int>(rng.index(static_cast<size_t>(b - a - 1)));
    };

    if (B_max > B_min) {
        // Bisection with random midpoints (graph-tool's random_bisect)
        int x_min = B_min, x_max = B_max;
        int x_mid = random_mid(x_min, x_max);
        double f_max = get_S(x_max);
        double f_min = get_S(x_min);
        double f_mid = get_S(x_mid);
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
            f_mid = get_S(x_mid);
            if (x_min == x_mid && (x_max - x_mid) <= 1) break;
        }
        while (x_max - x_mid > 1 || x_mid - x_min > 1) {
            bool upper = x_max - x_mid > x_mid - x_min;
            int x = upper ? random_mid(x_mid, x_max) : random_mid(x_min, x_mid);
            double f_x = get_S(x);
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

    for (const auto& kv : cache) {
        if (kv.second.S < out.S) {
            out.S = kv.second.S;
            out.b = kv.second.b;
        }
    }
    return out;
}

// Refinement, as graph-tool's refine_loop() (inference/minimize.py): a strict
// merge step towards round(B * r) blocks, in which no merge raises the
// description length, followed by up to `mh_sweeps` single-node sweeps. The
// step is kept if the description length did not rise, and steps are repeated
// until one changes it by a fraction of at most `epsilon`. No block is
// created, so a partition within its ranges stays within them.
template <class MakeState>
BpSearchResult bp_multilevel_refine(const BpSearchResult& start, MakeState&& make_state,
                                    int B0_min, int B1_min,
                                    const BpSearchParams& p, BpRng& rng) {
    BpSearchResult out = start;
    if (!std::isfinite(start.S)) return out;
    std::unique_ptr<BipartiteBlockState> st = make_state(start.b);
    const int lo[2] = {B0_min, B1_min};
    const bool both[2] = {true, true};
    const double r = std::min(0.99, std::max(0.05, p.r));
    std::vector<int> verts(st->g->N);
    std::iota(verts.begin(), verts.end(), 0);
    rng.shuffle(verts);

    double delta = p.epsilon + 1.0;
    while (delta > p.epsilon) {
        Rcpp::checkUserInterrupt();
        int B = st->B_type[0] + st->B_type[1];
        if (B <= lo[0] + lo[1]) break;
        int B_next = std::max(std::min(B - 1, static_cast<int>(std::lround(B * r))),
                              lo[0] + lo[1]);
        st->merge_sweep_levels(B_next, lo, both, p.merge_sweeps, rng, true);
        for (int i = 0; i < p.mh_sweeps; ++i) {
            double dS = st->level_sweep(rng, verts, B_next, lo[0], lo[1]);
            if (std::abs(dS) < 1e-8) break;
        }
        double S = st->entropy();
        double dS = S - out.S;
        if (dS <= 0.0) {
            out.S = S;
            out.b = st->b;
        } else {
            st = make_state(out.b);
            dS = 0.0;
        }
        delta = std::abs(out.S != 0.0 ? dS / out.S : dS);
    }
    return out;
}

// [[Rcpp::export]]
double cpp_bipartite_entropy(SEXP pointer,
                             Rcpp::IntegerVector type_vec,
                             Rcpp::IntegerVector blocks,
                             bool degree_corrected,
                             bool distributed,
                             bool bp_edge_prior,
                             Rcpp::NumericMatrix W,
                             Rcpp::CharacterVector cov_types,
                             Rcpp::List cov_params,
                             Rcpp::NumericVector eweight,
                             double q_max) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    BpGraphData gd = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);
    std::vector<int> b0(gd.N);
    for (int i = 0; i < gd.N; ++i) b0[i] = blocks[i] - 1;
    BipartiteBlockState st(&gd, b0, degree_corrected, distributed, bp_edge_prior, true);
    return st.entropy();
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_bipartite_check_moves(SEXP pointer,
                                              Rcpp::IntegerVector type_vec,
                                              Rcpp::IntegerVector blocks,
                                              bool degree_corrected,
                                              bool distributed,
                                              bool bp_edge_prior,
                                              Rcpp::NumericMatrix W,
                                              Rcpp::CharacterVector cov_types,
                                              Rcpp::List cov_params,
                                              Rcpp::NumericVector eweight,
                                              int nmoves,
                                              double q_max) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    BpGraphData gd = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);
    std::vector<int> b0(gd.N);
    for (int i = 0; i < gd.N; ++i) b0[i] = blocks[i] - 1;
    BipartiteBlockState st(&gd, b0, degree_corrected, distributed, bp_edge_prior, true);

    Rcpp::RNGScope scope;
    BpRng rng;
    Rcpp::NumericVector diffs(nmoves);
    for (int m = 0; m < nmoves; ++m) {
        if (gd.N == 0) { diffs[m] = 0.0; continue; }
        int v = static_cast<int>(rng.index(static_cast<size_t>(gd.N)));
        int t = gd.vtype[v];
        int s;
        if (rng.unif() < 0.2) {
            s = -1;
        } else {
            const auto& act = st.active_by_type[t];
            s = act[rng.index(act.size())];
        }
        double S0 = st.entropy();
        double dS = st.move_delta(v, s);
        st.move_vertex(v, s);
        double S1 = st.entropy();
        diffs[m] = (S1 - S0) - dS;
    }
    return diffs;
}

// [[Rcpp::export]]
Rcpp::List cpp_bipartite_minimize(SEXP pointer,
                                  Rcpp::IntegerVector type_vec,
                                  bool degree_corrected,
                                  bool distributed,
                                  bool bp_edge_prior,
                                  Rcpp::NumericMatrix W,
                                  Rcpp::CharacterVector cov_types,
                                  Rcpp::List cov_params,
                                  Rcpp::NumericVector eweight,
                                  int B0_min, int B0_max,
                                  int B1_min, int B1_max,
                                  double r_shrink,
                                  int n_cand,
                                  int mh_sweeps,
                                  bool refine,
                                  double q_max,
                                  Rcpp::Nullable<Rcpp::IntegerVector> init_blocks = R_NilValue) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    BpGraphData gd = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);

    Rcpp::RNGScope scope;
    BpRng rng;

    if (gd.N == 0) {
        return Rcpp::List::create(
            Rcpp::Named("blocks") = Rcpp::IntegerVector(0),
            Rcpp::Named("description_length") = 0.0,
            Rcpp::Named("B0") = 0,
            Rcpp::Named("B1") = 0
        );
    }

    int N0 = gd.N_type[0], N1 = gd.N_type[1];
    B0_min = std::max(N0 > 0 ? 1 : 0, std::min(B0_min, N0));
    B0_max = std::max(B0_min, std::min(B0_max, N0));
    B1_min = std::max(N1 > 0 ? 1 : 0, std::min(B1_min, N1));
    B1_max = std::max(B1_min, std::min(B1_max, N1));

    // Initialize: either user-supplied init_blocks or singleton blocks
    std::vector<int> b0(gd.N);
    if (init_blocks.isNotNull()) {
        Rcpp::IntegerVector ib(init_blocks);
        for (int i = 0; i < gd.N; ++i) b0[i] = ib[i] - 1;
    } else {
        std::iota(b0.begin(), b0.end(), 0);
    }

    auto make_state = [&](const std::vector<int>& bb) {
        return std::make_unique<BipartiteBlockState>(&gd, bb, degree_corrected, distributed,
                                                     bp_edge_prior, true);
    };
    BpSearchParams sp;
    sp.r = r_shrink;
    sp.merge_sweeps = std::max(1, n_cand);
    sp.mh_sweeps = std::max(0, mh_sweeps);
    BpSearchResult found = bp_multilevel_search(b0, make_state, B0_min, B0_max, B1_min, B1_max,
                                                init_blocks.isNull(), sp, rng);

    if (refine) found = bp_multilevel_refine(found, make_state, B0_min, B1_min, sp, rng);

    double best_S = found.S;
    Rcpp::IntegerVector best_b;
    int best_B0, best_B1;
    {
        auto st = make_state(found.b);
        best_b = st->canonical_blocks();
        best_B0 = st->B_type[0];
        best_B1 = st->B_type[1];
    }

    return Rcpp::List::create(
        Rcpp::Named("blocks") = best_b,
        Rcpp::Named("description_length") = best_S,
        Rcpp::Named("B0") = best_B0,
        Rcpp::Named("B1") = best_B1
    );
}

// [[Rcpp::export]]
Rcpp::List cpp_bipartite_mcmc(SEXP pointer,
                              Rcpp::IntegerVector type_vec,
                              Rcpp::IntegerVector blocks,
                              bool degree_corrected,
                              bool distributed,
                              bool bp_edge_prior,
                              Rcpp::NumericMatrix W,
                              Rcpp::CharacterVector cov_types,
                              Rcpp::List cov_params,
                              Rcpp::NumericVector eweight,
                              Rcpp::List mcmc_opts,
                              Rcpp::List eq_opts,
                              double q_max) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    BpGraphData gd = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);
    std::vector<int> b0(gd.N);
    for (int i = 0; i < gd.N; ++i) b0[i] = blocks[i] - 1;
    BipartiteBlockState st(&gd, b0, degree_corrected, distributed, bp_edge_prior, true);

    Rcpp::RNGScope scope;
    BpRng rng;

    double beta = Rcpp::as<double>(mcmc_opts["beta"]);
    double d_empty = Rcpp::as<double>(mcmc_opts["d"]);
    int niter = static_cast<int>(Rcpp::as<double>(mcmc_opts["niter"]));
    bool multiflip = Rcpp::as<bool>(mcmc_opts["multiflip"]);
    int gibbs_sweeps = mcmc_opts.containsElementNamed("gibbs_sweeps")
        ? std::max(1, static_cast<int>(Rcpp::as<double>(mcmc_opts["gibbs_sweeps"]))) : 10;
    int B0_min = gd.N_type[0] > 0 ? 1 : 0;
    int B0_max = gd.N_type[0];
    int B1_min = gd.N_type[1] > 0 ? 1 : 0;
    int B1_max = gd.N_type[1];

    std::string mode = eq_opts.containsElementNamed("mode")
        ? Rcpp::as<std::string>(eq_opts["mode"]) : "sweep";
    bool do_eq = (mode == "equilibrate" || mode == "anneal");
    double wait_d = eq_opts.containsElementNamed("wait") ? Rcpp::as<double>(eq_opts["wait"]) : 0.0;
    int wait = std::isfinite(wait_d) ? static_cast<int>(wait_d) : 0;
    double nbreaks_d = eq_opts.containsElementNamed("nbreaks") ? Rcpp::as<double>(eq_opts["nbreaks"]) : 1.0;
    int nbreaks = std::isfinite(nbreaks_d) ? static_cast<int>(nbreaks_d) : 1;
    double force_d = eq_opts.containsElementNamed("force_niter") ? Rcpp::as<double>(eq_opts["force_niter"]) : -1.0;
    double max_d = eq_opts.containsElementNamed("max_niter") ? Rcpp::as<double>(eq_opts["max_niter"]) : static_cast<double>(niter);
    bool collect = eq_opts.containsElementNamed("collect") && Rcpp::as<bool>(eq_opts["collect"]);
    double thin_d = eq_opts.containsElementNamed("thin") ? Rcpp::as<double>(eq_opts["thin"]) : 1.0;
    int thin = std::max(1, std::isfinite(thin_d) ? static_cast<int>(thin_d) : 1);
    bool record_history = eq_opts.containsElementNamed("history") && Rcpp::as<bool>(eq_opts["history"]);

    int total_sweeps;
    bool fixed_niter = false;
    if (do_eq && force_d > 0.0 && std::isfinite(force_d)) {
        total_sweeps = static_cast<int>(force_d);
        fixed_niter = true;
    } else if (do_eq) {
        total_sweeps = std::isfinite(max_d) ? static_cast<int>(max_d) : 1000000;
    } else {
        total_sweeps = niter;
        fixed_niter = true;
    }

    int n_attempts = 0, n_accepted = 0;
    double S_init = st.entropy();
    double S_cur = S_init;
    double S_min = S_cur, S_max = S_cur;
    int break_count = 0, no_break = 0;

    std::vector<double> hist_entropy;
    std::vector<int> hist_iter;
    std::vector<double> sample_entropies;
    Rcpp::List samples;
    int actual_sweeps = 0;

    for (int sw = 1; sw <= total_sweeps; ++sw) {
        Rcpp::checkUserInterrupt();
        st.mcmc_sweep(beta, d_empty, multiflip, B0_min, B0_max, B1_min, B1_max,
                      rng, n_attempts, n_accepted, gibbs_sweeps);
        S_cur = st.entropy();
        actual_sweeps = sw;
        if (record_history) {
            hist_iter.push_back(sw);
            hist_entropy.push_back(S_cur);
        }
        if (collect && (sw % thin == 0)) {
            samples.push_back(st.canonical_blocks());
            sample_entropies.push_back(S_cur);
        }
        if (do_eq && !fixed_niter && wait > 0) {
            if (S_cur < S_min - 1e-9 || S_cur > S_max + 1e-9) {
                S_min = std::min(S_min, S_cur);
                S_max = std::max(S_max, S_cur);
                break_count++;
                no_break = 0;
            } else {
                no_break++;
                if (no_break >= wait && break_count >= nbreaks) break;
            }
        }
    }

    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("blocks") = st.canonical_blocks(),
        Rcpp::Named("entropy") = S_cur,
        Rcpp::Named("dS") = S_cur - S_init,
        Rcpp::Named("B0") = st.B_type[0],
        Rcpp::Named("B1") = st.B_type[1],
        Rcpp::Named("nattempts") = static_cast<double>(n_attempts),
        Rcpp::Named("nmoves") = static_cast<double>(n_accepted),
        Rcpp::Named("niter") = static_cast<double>(actual_sweeps)
    );
    if (record_history) {
        out["history"] = Rcpp::DataFrame::create(
            Rcpp::Named("iter") = hist_iter,
            Rcpp::Named("entropy") = hist_entropy
        );
    }
    if (collect) {
        out["samples"] = samples;
        out["sample_entropies"] = sample_entropies;
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector cpp_nested_bipartite_entropy(SEXP pointer,
                                                 Rcpp::IntegerVector type_vec,
                                                 Rcpp::List levels,
                                                 bool degree_corrected,
                                                 bool distributed,
                                                 bool bp_edge_prior,
                                                 Rcpp::NumericMatrix W,
                                                 Rcpp::CharacterVector cov_types,
                                                 Rcpp::List cov_params,
                                                 Rcpp::NumericVector eweight,
                                                 double q_max) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    int L = levels.size();
    Rcpp::NumericVector lev_S(L);

    BpGraphData cur_g = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);
    for (int l = 0; l < L; ++l) {
        Rcpp::IntegerVector bl = levels[l];
        if (bl.size() != cur_g.N) {
            Rcpp::stop("Level %d block vector length (%d) does not match level vertex count (%d)",
                       l + 1, static_cast<int>(bl.size()), cur_g.N);
        }
        std::vector<int> b0(cur_g.N);
        for (int i = 0; i < cur_g.N; ++i) b0[i] = bl[i] - 1;
        bool is_top = (l == L - 1);
        BipartiteBlockState st(&cur_g, b0, (l == 0) ? degree_corrected : false,
                               distributed, bp_edge_prior, is_top, l > 0);
        lev_S[l] = st.entropy();
        if (!is_top) {
            cur_g = build_upper_bp_graph(st);
        }
    }
    return lev_S;
}

// [[Rcpp::export]]
Rcpp::List cpp_nested_bipartite_minimize(SEXP pointer,
                                         Rcpp::IntegerVector type_vec,
                                         bool degree_corrected,
                                         bool distributed,
                                         bool bp_edge_prior,
                                         Rcpp::NumericMatrix W,
                                         Rcpp::CharacterVector cov_types,
                                         Rcpp::List cov_params,
                                         Rcpp::NumericVector eweight,
                                         double r_shrink,
                                         int n_cand,
                                         int mh_sweeps,
                                         double q_max) {
    bp_log_q().init((!std::isfinite(q_max) || q_max > 10000) ? 10000 : static_cast<size_t>(std::max(100.0, q_max)));
    const Graph& g = get_graph(pointer);
    BpGraphData cur_g = build_bp_graph(g, type_vec, W, cov_types, cov_params, eweight);

    Rcpp::RNGScope scope;
    BpRng rng;

    Rcpp::List levels;
    std::vector<double> level_entropies;

    if (cur_g.N == 0) {
        return Rcpp::List::create(
            Rcpp::Named("levels") = levels,
            Rcpp::Named("level_entropies") = Rcpp::NumericVector(0),
            Rcpp::Named("description_length") = 0.0
        );
    }

    BpSearchParams sp;
    sp.r = r_shrink;
    sp.merge_sweeps = std::max(1, n_cand);
    sp.mh_sweeps = std::max(0, mh_sweeps);

    int max_levels = 20;
    for (int l = 0; l < max_levels; ++l) {
        Rcpp::checkUserInterrupt();
        int N0 = cur_g.N_type[0], N1 = cur_g.N_type[1];
        int B0_min = N0 > 0 ? 1 : 0;
        int B1_min = N1 > 0 ? 1 : 0;

        // Fit level l with flat bipartite minimization
        std::vector<int> b0(cur_g.N);
        std::iota(b0.begin(), b0.end(), 0);
        auto make_state = [&](const std::vector<int>& bb) {
            return std::make_unique<BipartiteBlockState>(&cur_g, bb,
                                                         (l == 0) ? degree_corrected : false,
                                                         distributed, bp_edge_prior, true, l > 0);
        };
        BpSearchResult found = bp_multilevel_search(b0, make_state, B0_min, N0, B1_min, N1,
                                                    true, sp, rng);
        found = bp_multilevel_refine(found, make_state, B0_min, B1_min, sp, rng);
        BipartiteBlockState st_best(&cur_g, found.b, (l == 0) ? degree_corrected : false,
                                    distributed, bp_edge_prior, true, l > 0);
        Rcpp::IntegerVector best_b = st_best.canonical_blocks();
        int best_B0 = st_best.B_type[0];
        int best_B1 = st_best.B_type[1];

        levels.push_back(best_b);

        // Stop if we reached (1, 1) or no further compression occurred
        if (best_B0 <= B0_min && best_B1 <= B1_min) {
            break;
        }
        if (l > 0 && best_B0 == N0 && best_B1 == N1) {
            // Force a final top level merging each type to 1 superblock
            Rcpp::IntegerVector top_b(best_B0 + best_B1);
            for (int i = 0; i < best_B0; ++i) top_b[i] = 1;
            for (int i = 0; i < best_B1; ++i) top_b[best_B0 + i] = (best_B0 > 0) ? 2 : 1;
            levels.push_back(top_b);
            break;
        }

        cur_g = build_upper_bp_graph(st_best);
    }

    // Compute exact nested level entropies (only top level includes edges_dl)
    Rcpp::NumericVector lev_S = cpp_nested_bipartite_entropy(
        pointer, type_vec, levels, degree_corrected, distributed, bp_edge_prior,
        W, cov_types, cov_params, eweight, q_max
    );
    double total_S = 0.0;
    for (R_xlen_t i = 0; i < lev_S.size(); ++i) total_S += lev_S[i];

    return Rcpp::List::create(
        Rcpp::Named("levels") = levels,
        Rcpp::Named("level_entropies") = lev_S,
        Rcpp::Named("description_length") = total_S
    );
}
