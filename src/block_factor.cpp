// Nested block-factor (Gaussian block covariance) state and sampler.
//
// Data: Z (N items x d coordinates), rows scaled to ||z||^2 = d; columns
// are i.i.d. samples. Model: a forest of latent factors on the correlation
// scale, every node a d-vector with unit variance per coordinate:
//   items      z_j = lambda_j y_{b(j)} + sqrt(1 - lambda_j^2) e_j
//   level h    y_g = a_g y_{p(g)}  + sqrt(1 - a_g^2) e_g      (non-roots)
//   roots      y_g ~ N(0, I)
// Loadings are uniform on a grid in (-1, 1) (item loadings in (0, 1) with
// positive = TRUE). Partitions take the nonparametric (microcanonical)
// partition prior of graph-tool at every level, and root indicators are
// coded for groups with at least two children.
//
// Structure rules: level-1 groups may be singletons (an item with no shared
// factor, z ~ N(0, I)); singleton groups are roots. Groups above level 1
// have at least two children: they form by pair moves and a size-2 root
// group dissolves when a child leaves. Leaving a non-root group of size 2 is
// skipped (no move enters such a state, so kernels stay reversible).
//
// Sampler: a partially collapsed Gibbs sweep. Draw every latent top-down;
// then, for each level, move its items with that level's latents
// integrated out and the parent latents fixed, followed by merge, split and
// reshuffle moves by sequential allocation (Dahl 2003) with loadings
// proposed jointly (at every level; the move is `split_merge`).
// Every latent is Gaussian with isotropic covariance given the tree, so a
// node holds a scalar precision and a d-vector: memory O((N + B) d), a sweep
// O(N B d).
//
// Layers: the d coordinates may be split into layers (conditions). All
// layers share the tree (partitions and parents); every loading is one per
// layer, and the latents of different layers are different coordinates. So
// given the tree the layers are independent, every evidence is a sum over
// layers of the one-layer formula, and each scalar a node holds (precision,
// observation variance, loading) becomes one per layer. An item that follows
// its group's factor in one layer only keeps a near-zero loading in the
// others.
//
// Spike (layers only): an item's loading in a layer is exactly zero with
// prior probability `spike`, and otherwise uniform on the grid, given that
// it is not zero in every layer. An item that is zero everywhere would be
// independent of its group, which is what a singleton already expresses.
// The condition holds for every item, singletons included (their loadings
// do not enter the likelihood), so its normalizing constant is the same in
// every state. With one layer the condition leaves the uniform grid, so
// nothing changes. Loadings of groups on their parents stay uniform.
//
// Count prior (the other form of the spike): for a group of n items and a
// layer, the number k of items with a non-zero loading is uniform on 0..n
// and the set of those items uniform among the sets of that size, so the
// pattern has probability 1 / ((n + 1) choose(n, k)); non-zero loadings are
// uniform on the grid. A group in which all or none of the items are active
// in a layer is cheap, and one in which half are is expensive, so two
// unrelated groups that are each active in a different layer do not merge
// for free. Items are not required to be active anywhere: an item that is
// zero in every layer of its group is independent of it.
// A group whose items are all zero in a layer says nothing about its factor
// there: its precision in that layer is zero. Seen from the level above it
// is an item with no observation in that layer, and the layer drops out of
// every evidence that involves it (marked by an infinite observation
// variance).
//
// The R reference implementation and its exactness checks live in gensbm
// (tools/prototypes/nested-block-factor*.R).

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace {

constexpr double NBF_NEG_INF = -std::numeric_limits<double>::infinity();

inline double lchoose_d(double n, double k) {
    return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0);
}
inline double t_part(double n, double B, double slg) {
    if (n <= 0) return 0.0;
    return lchoose_d(n - 1.0, B - 1.0) + std::lgamma(n + 1.0) - slg - std::lgamma(B + 1.0) + std::log(n);
}
inline double t_root(double B, double R) {
    if (B <= 0) return 0.0;
    return std::log(B + 1.0) + lchoose_d(B, R);
}
inline double lse(const double* x, size_t n) {
    double m = NBF_NEG_INF;
    for (size_t i = 0; i < n; ++i) m = std::max(m, x[i]);
    if (!std::isfinite(m)) return m;
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += std::exp(x[i] - m);
    return m + std::log(s);
}
inline double lse(const std::vector<double>& x) { return lse(x.data(), x.size()); }
inline int draw_log(const double* lp, size_t n) {
    double m = NBF_NEG_INF;
    for (size_t i = 0; i < n; ++i) m = std::max(m, lp[i]);
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) s += std::exp(lp[i] - m);
    double u = R::unif_rand() * s, c = 0.0;
    for (size_t i = 0; i < n; ++i) {
        c += std::exp(lp[i] - m);
        if (u < c) return static_cast<int>(i);
    }
    return static_cast<int>(n) - 1;
}
inline int draw_log(const std::vector<double>& lp) { return draw_log(lp.data(), lp.size()); }
inline int rand_index(int n) {
    int k = static_cast<int>(R::unif_rand() * n);
    return k >= n ? n - 1 : k;
}
inline double dot(const double* a, const double* b, int d) {
    double s = 0.0;
    for (int k = 0; k < d; ++k) s += a[k] * b[k];
    return s;
}

// Log evidence (dropping -d/2 log 2 pi) of an item x (||x||^2 = xx,
// observation variance e) under N(a m, (1 - a^2 (1 - v) + e) I).
inline double ev_one(double xx, double xm, double mm, double v, double e, double a, int d) {
    double a2 = a * a;
    double s2 = 1.0 - a2 * (1.0 - v) + e;
    return -0.5 * d * std::log(s2) - (xx - 2.0 * a * xm + a2 * mm) / (2.0 * s2);
}

struct Level {
    int d = 0, nl = 1;
    std::vector<char> alive;
    std::vector<int> parent, size;
    std::vector<double> a, Pc;      // cap x nl
    std::vector<double> Hc, Y;      // cap x d
    int cap() const { return static_cast<int>(alive.size()); }
    void grow(int add) {
        int c = cap() + add;
        alive.resize(c, 0); parent.resize(c, -1); size.resize(c, 0);
        a.resize(static_cast<size_t>(c) * nl, 0.0); Pc.resize(static_cast<size_t>(c) * nl, 0.0);
        Hc.resize(static_cast<size_t>(c) * d, 0.0); Y.resize(static_cast<size_t>(c) * d, 0.0);
    }
    int n_alive() const { int n = 0; for (char x : alive) n += x; return n; }
};

struct ProductGrid {
    std::vector<double> mu, logw;
    std::vector<std::vector<std::pair<int, int>>> pairs;
};

ProductGrid make_product_grid(const std::vector<double>& ai, const std::vector<double>& ag) {
    std::vector<std::pair<double, std::pair<int, int>>> all;
    for (int i = 0; i < static_cast<int>(ai.size()); ++i)
        for (int j = 0; j < static_cast<int>(ag.size()); ++j)
            all.push_back({std::round(ai[i] * ag[j] * 1e12) / 1e12, {i, j}});
    std::sort(all.begin(), all.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    ProductGrid pg;
    double tot = static_cast<double>(all.size());
    for (size_t k = 0; k < all.size(); ++k) {
        if (pg.mu.empty() || all[k].first != pg.mu.back()) {
            pg.mu.push_back(all[k].first);
            pg.pairs.emplace_back();
        }
        pg.pairs.back().push_back(all[k].second);
    }
    for (auto& p : pg.pairs) pg.logw.push_back(std::log(p.size() / tot));
    return pg;
}

struct State {
    int N = 0, d = 0, L = 0, nl = 1;
    double spike = 0.0;             // prior probability of a zero item loading in a layer
    bool count_prior = false;       // count prior on each group's active set instead
    bool spk() const { return nl > 1 && (spike > 0.0 || count_prior); }
    // log prior of the activity pattern of a group of n items with k active in a layer
    static double pattern_lp(int n, int k) { return -std::log(n + 1.0) - lchoose_d(n, k); }
    std::vector<int> lo, dl;        // first coordinate and size of each layer
    std::vector<double> Z;          // row-major N x d
    std::vector<double> xx;         // N x nl: squared norm per layer
    std::vector<double> a_gene, a_free;
    std::vector<int> g0;            // level-1 group of each item
    std::vector<double> lam;        // N x nl
    std::vector<Level> lev;         // lev[0] = level 1 groups, ..., lev[L-1] = top
    ProductGrid pg_free;
    // per-sweep counters
    int skipped = 0, sm_split = 0, sm_merge = 0, sm_try_split = 0, sm_try_merge = 0;
    int sm_split_up = 0, sm_merge_up = 0;
    int sm_reshuffle = 0, sm_reshuffle_up = 0, sm_try_reshuffle = 0;
    // second anchors of the merge, split and reshuffle moves: N x nb_k
    const std::vector<int>* nb = nullptr;
    int nb_k = 0;

    const double* zrow(int j) const { return Z.data() + static_cast<size_t>(j) * d; }
    double dotl(const double* x, const double* y, int q) const { return dot(x + lo[q], y + lo[q], dl[q]); }
    double sql(const double* x, int q) const { return dotl(x, x, q); }

    // parent prior of group g at level h, per layer: h0 = mu0 / s0 (d
    // coordinates) and p0 = 1 / s0 (one per layer)
    void parent_prior(int h, int g, double* h0, double* p0) const {
        const Level& lv = lev[h];
        int par = lv.parent[g];
        if (h == L - 1 || par < 0) {
            std::fill(h0, h0 + d, 0.0);
            std::fill(p0, p0 + nl, 1.0);
            return;
        }
        const double* y = lev[h + 1].Y.data() + static_cast<size_t>(par) * d;
        for (int q = 0; q < nl; ++q) {
            double ag = lv.a[static_cast<size_t>(g) * nl + q], s0 = 1.0 - ag * ag;
            p0[q] = 1.0 / s0;
            for (int k = lo[q]; k < lo[q] + dl[q]; ++k) h0[k] = (ag / s0) * y[k];
        }
    }

    void recompute() {
        for (int h = 0; h < L; ++h) {
            Level& lv = lev[h];
            std::fill(lv.Hc.begin(), lv.Hc.end(), 0.0);
            std::fill(lv.Pc.begin(), lv.Pc.end(), 0.0);
            std::fill(lv.size.begin(), lv.size.end(), 0);
            if (h == 0) {
                for (int j = 0; j < N; ++j) {
                    int g = g0[j];
                    double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                    const double* x = zrow(j);
                    for (int q = 0; q < nl; ++q) {
                        double a = lam[static_cast<size_t>(j) * nl + q], den = 1.0 - a * a;
                        lv.Pc[static_cast<size_t>(g) * nl + q] += a * a / den;
                        for (int k = lo[q]; k < lo[q] + dl[q]; ++k) H[k] += (a / den) * x[k];
                    }
                    lv.size[g]++;
                }
            } else {
                const Level& pv = lev[h - 1];
                for (int c = 0; c < pv.cap(); ++c) {
                    if (!pv.alive[c] || pv.parent[c] < 0) continue;
                    int g = pv.parent[c];
                    double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                    const double* x = pv.Hc.data() + static_cast<size_t>(c) * d;
                    for (int q = 0; q < nl; ++q) {
                        double pc = pv.Pc[static_cast<size_t>(c) * nl + q];
                        if (!(pc > 0.0)) continue;   // no observation in this layer
                        double e = 1.0 / pc;
                        double a = pv.a[static_cast<size_t>(c) * nl + q], den = 1.0 - a * a + e;
                        lv.Pc[static_cast<size_t>(g) * nl + q] += a * a / den;
                        for (int k = lo[q]; k < lo[q] + dl[q]; ++k) H[k] += (a / den) * x[k] / pc;
                    }
                    lv.size[g]++;
                }
            }
        }
    }

    void draw_latents() {
        std::vector<double> h0(d), p0(nl);
        for (int h = L - 1; h >= 0; --h) {
            Level& lv = lev[h];
            for (int g = 0; g < lv.cap(); ++g) {
                if (!lv.alive[g]) continue;
                parent_prior(h, g, h0.data(), p0.data());
                const double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                double* y = lv.Y.data() + static_cast<size_t>(g) * d;
                for (int q = 0; q < nl; ++q) {
                    double P = lv.Pc[static_cast<size_t>(g) * nl + q] + p0[q], sd = 1.0 / std::sqrt(P);
                    for (int k = lo[q]; k < lo[q] + dl[q]; ++k) y[k] = (H[k] + h0[k]) / P + sd * R::norm_rand();
                }
            }
        }
    }

    void move_level(int h);
    void split_merge(int h, int n_prop);
};

void State::move_level(int h) {
    Level& lv = lev[h];
    const bool has_up = h < L - 1;
    const std::vector<double>& ag = (h == 0) ? a_gene : a_free;
    const int G = static_cast<int>(ag.size());
    const double lw = -std::log(static_cast<double>(G));
    const size_t nls = static_cast<size_t>(nl);

    // items: genes (h = 0) or free nodes of the level below
    std::vector<int> items;
    std::vector<double> X;   // item rows, indexed by item slot
    std::vector<double> ee, xxi;   // slot x nl
    int* mem; double* ld;          // ld: slot x nl
    int n_slots;
    if (h == 0) {
        n_slots = N;
        items.resize(N);
        std::iota(items.begin(), items.end(), 0);
        mem = g0.data(); ld = lam.data();
        ee.assign(static_cast<size_t>(N) * nl, 0.0);
        xxi = xx;
    } else {
        Level& pv = lev[h - 1];
        n_slots = pv.cap();
        for (int c = 0; c < n_slots; ++c) if (pv.alive[c] && pv.size[c] >= 2) items.push_back(c);
        if (items.size() < 2) return;
        X.assign(static_cast<size_t>(n_slots) * d, 0.0);
        ee.assign(static_cast<size_t>(n_slots) * nl, std::numeric_limits<double>::infinity());
        xxi.assign(static_cast<size_t>(n_slots) * nl, 0.0);
        for (int c : items) {
            double* xr = X.data() + static_cast<size_t>(c) * d;
            const double* H = pv.Hc.data() + static_cast<size_t>(c) * d;
            for (int q = 0; q < nl; ++q) {
                double pc = pv.Pc[c * nls + q];
                if (!(pc > 0.0)) continue;   // no observation: ee stays infinite, the row zero
                for (int k = lo[q]; k < lo[q] + dl[q]; ++k) xr[k] = H[k] / pc;
                ee[c * nls + q] = 1.0 / pc;
                xxi[c * nls + q] = sql(xr, q);
            }
        }
        mem = pv.parent.data(); ld = pv.a.data();
    }
    auto xrow = [&](int c) -> const double* {
        return h == 0 ? zrow(c) : X.data() + static_cast<size_t>(c) * d;
    };
    const int Bf_l = static_cast<int>(items.size());

    // full posterior statistics of the level's groups
    int cap = lv.cap();
    std::vector<double> Hf(lv.Hc), Pf(lv.Pc), HH(static_cast<size_t>(cap) * nl, 0.0), h0(d), p0(nl);
    for (int g = 0; g < cap; ++g) {
        if (!lv.alive[g]) continue;
        parent_prior(h, g, h0.data(), p0.data());
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        for (int k = 0; k < d; ++k) H[k] += h0[k];
        for (int q = 0; q < nl; ++q) { Pf[g * nls + q] += p0[q]; HH[g * nls + q] = sql(H, q); }
    }
    // count prior: items with a non-zero loading, per group and layer
    const bool count_mode = (h == 0) && nl > 1 && count_prior;
    std::vector<int> kact;
    if (count_mode) {
        kact.assign(static_cast<size_t>(cap) * nl, 0);
        for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q) if (lam[j * nls + q] != 0.0) kact[g0[j] * nls + q]++;
    }
    auto ensure_cap = [&]() -> int {
        for (int g = 0; g < lv.cap(); ++g) if (!lv.alive[g]) return g;
        int old = lv.cap();
        lv.grow(std::max(16, old));
        if (count_mode) kact.resize(static_cast<size_t>(lv.cap()) * nl, 0);
        Hf.resize(static_cast<size_t>(lv.cap()) * d, 0.0);
        Pf.resize(static_cast<size_t>(lv.cap()) * nl, 0.0); HH.resize(static_cast<size_t>(lv.cap()) * nl, 0.0);
        return old;
    };
    auto alloc = [&]() -> int {
        int g = ensure_cap();
        lv.alive[g] = 1; lv.size[g] = 0; lv.parent[g] = -1;
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        std::fill(H, H + d, 0.0);
        for (int q = 0; q < nl; ++q) { lv.a[g * nls + q] = 0.0; Pf[g * nls + q] = 1.0; HH[g * nls + q] = 0.0; }
        if (count_mode) for (int q = 0; q < nl; ++q) kact[g * nls + q] = 0;
        return g;
    };
    // a: one loading per layer
    auto add_to = [&](int g, int c, const double* a) {
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        const double* x = xrow(c);
        for (int q = 0; q < nl; ++q) {
            ld[c * nls + q] = a[q];
            if (count_mode && a[q] != 0.0) kact[g * nls + q]++;
            if (!std::isfinite(ee[c * nls + q])) continue;
            double den = 1.0 - a[q] * a[q] + ee[c * nls + q];
            for (int k = lo[q]; k < lo[q] + dl[q]; ++k) H[k] += (a[q] / den) * x[k];
            Pf[g * nls + q] += a[q] * a[q] / den;
            HH[g * nls + q] = sql(H, q);
        }
        lv.size[g]++;
        mem[c] = g;
    };

    // random order
    std::vector<int> ord(items);
    for (int i = static_cast<int>(ord.size()) - 1; i > 0; --i) std::swap(ord[i], ord[rand_index(i + 1)]);

    std::vector<double> lp, grid_lp(G), a_new(nl), a_oth(nl), e0(nl);
    const bool use_spike = (h == 0) && spk() && !count_mode;   // fixed spike
    const double l_spike = use_spike ? std::log(spike) : 0.0;
    const double l_slab = use_spike ? std::log1p(-spike) : 0.0;
    const double l_norm = use_spike ? std::log1p(-std::pow(spike, nl)) : 0.0;
    // count prior: log weights of joining group g inactive / active in layer q
    auto count_lw = [&](int g, int q, double* lw_off, double* lw_on) {
        int s = lv.size[g], k = kact[g * nls + q];
        double base = pattern_lp(s, k);
        *lw_off = pattern_lp(s + 1, k) - base;
        *lw_on = pattern_lp(s + 1, k + 1) - base;
    };
    const double* e_now = nullptr; const double* xc_now = nullptr;   // the item being moved
    auto alone_ev = [&](int q) { return -0.5 * dl[q] * std::log(1.0 + e_now[q]) - xc_now[q] / (2.0 * (1.0 + e_now[q])); };
    std::vector<int> kind, tgt;   // kind: 0 root, 1 join, 2 new_root, 3 pair
    std::vector<int> gl, roots_o;
    const ProductGrid& pg = pg_free;
    const int Gm = static_cast<int>(pg.mu.size());
    std::vector<double> pair_ll;   // roots_o x nl x Gm (for sampling the chosen pair)

    for (int c : ord) {
        const double* x = xrow(c);
        const double* e = ee.data() + c * nls;
        const double* xc = xxi.data() + c * nls;
        e_now = e; xc_now = xc;
        int cur = mem[c];
        if (cur >= 0) {
            if (lv.size[cur] == 2 && lv.parent[cur] >= 0) { skipped++; continue; }
            if (h >= 1 && lv.size[cur] == 2) {
                for (int o : items) if (o != c && mem[o] == cur) {
                    mem[o] = -1;
                    for (int q = 0; q < nl; ++q) ld[o * nls + q] = 0.0;
                }
                lv.alive[cur] = 0; lv.size[cur] = 0;
            } else {
                double* H = Hf.data() + static_cast<size_t>(cur) * d;
                for (int q = 0; q < nl; ++q) {
                    if (count_mode && ld[c * nls + q] != 0.0) kact[cur * nls + q]--;
                    if (!std::isfinite(e[q])) continue;
                    double a = ld[c * nls + q], den = 1.0 - a * a + e[q];
                    for (int k = lo[q]; k < lo[q] + dl[q]; ++k) H[k] -= (a / den) * x[k];
                    Pf[cur * nls + q] -= a * a / den;
                    HH[cur * nls + q] = sql(H, q);
                }
                lv.size[cur]--;
                if (lv.size[cur] == 0) { lv.alive[cur] = 0; lv.parent[cur] = -1; }
            }
            mem[c] = -1;
        }
        // counts in the removed state
        gl.clear();
        double n_h = 0, slg_h = 0; int Bf_h = 0, Rf_h = 0;
        for (int g = 0; g < lv.cap(); ++g) {
            if (!lv.alive[g]) continue;
            gl.push_back(g);
            n_h += lv.size[g]; slg_h += std::lgamma(lv.size[g] + 1.0);
            if (lv.size[g] >= 2) { Bf_h++; if (lv.parent[g] < 0) Rf_h++; }
        }
        const int B_h = static_cast<int>(gl.size());
        auto Rr = [&](double B, double R) { return has_up ? t_root(B, R) : 0.0; };
        int Ro_l = 0;
        if (h >= 1) {
            roots_o.clear();
            for (int o : items) if (o != c && mem[o] < 0) roots_o.push_back(o);
            Ro_l = static_cast<int>(roots_o.size());
        }
        auto Rl = [&](double R) { return h >= 1 ? t_root(Bf_l, R) : 0.0; };
        double ev_root = 0.0;
        for (int q = 0; q < nl; ++q) if (std::isfinite(e[q])) ev_root += -0.5 * dl[q] * std::log(1.0 + e[q]) - xc[q] / (2.0 * (1.0 + e[q]));
        // log evidence over the grid of joining group g, in layer q
        auto join_grid = [&](int g, int q, bool with_prior) {
            const double* H = Hf.data() + static_cast<size_t>(g) * d;
            double P = Pf[g * nls + q];
            if (!std::isfinite(e[q])) {
                // no observation in this layer: the loading keeps its prior
                for (int t = 0; t < G; ++t) grid_lp[t] = with_prior ? lw : 0.0;
                return;
            }
            double xm = dotl(H, x, q) / P, mm = HH[g * nls + q] / (P * P), v = 1.0 / P;
            for (int t = 0; t < G; ++t) grid_lp[t] = ev_one(xc[q], xm, mm, v, e[q], ag[t], dl[q]) + (with_prior ? lw : 0.0);
        };
        lp.clear(); kind.clear(); tgt.clear();
        if (h >= 1) {
            lp.push_back(-(t_part(n_h, B_h, slg_h) + Rr(Bf_h, Rf_h) + Rl(Ro_l + 1)) + ev_root);
            kind.push_back(0); tgt.push_back(-1);
        }
        // item-level spike: log pi + evidence of a zero loading, per layer
        double ev_zero_all = 0.0;
        if (use_spike) {
            for (int q = 0; q < nl; ++q) {
                e0[q] = l_spike - 0.5 * dl[q] * std::log(1.0 + e[q]) - xc[q] / (2.0 * (1.0 + e[q]));
                ev_zero_all += e0[q];
            }
        }
        for (int g : gl) {
            double ev = 0.0;
            if (count_mode) {
                for (int q = 0; q < nl; ++q) {
                    double lw_off, lw_on;
                    count_lw(g, q, &lw_off, &lw_on);
                    join_grid(g, q, true);
                    double two[2] = {lw_off + alone_ev(q), lw_on + lse(grid_lp)};
                    ev += lse(two, 2);
                }
            } else if (!use_spike) {
                for (int q = 0; q < nl; ++q) { join_grid(g, q, true); ev += lse(grid_lp); }
            } else {
                // sum over the loadings of every layer (zero or on the grid),
                // minus the case of all zeros, renormalized
                for (int q = 0; q < nl; ++q) {
                    join_grid(g, q, true);
                    double two[2] = {e0[q], l_slab + lse(grid_lp)};
                    ev += lse(two, 2);
                }
                ev += std::log1p(-std::exp(std::min(ev_zero_all - ev, -1e-12))) - l_norm;
            }
            int s = lv.size[g];
            double rr = has_up ? (s == 1 ? t_root(Bf_h + 1, Rf_h + 1) : t_root(Bf_h, Rf_h)) : 0.0;
            lp.push_back(-(t_part(n_h + 1, B_h, slg_h + std::log(s + 1.0)) + rr + Rl(Ro_l)) + ev);
            kind.push_back(1); tgt.push_back(g);
        }
        if (h == 0) {
            lp.push_back(-(t_part(n_h + 1, B_h + 1, slg_h) + Rr(Bf_h, Rf_h)) + ev_root);
            kind.push_back(2); tgt.push_back(-1);
        } else if (Ro_l > 0) {
            pair_ll.assign(static_cast<size_t>(Ro_l) * nl * Gm, 0.0);
            double pri = -(t_part(n_h + 2, B_h + 1, slg_h + std::lgamma(3.0)) + Rr(Bf_h + 1, Rf_h + 1) + Rl(Ro_l - 1));
            for (int r = 0; r < Ro_l; ++r) {
                int o = roots_o[r];
                const double* xo = xrow(o);
                double ev_pair = 0.0, ev_o = 0.0;
                for (int q = 0; q < nl; ++q) {
                    double eo = ee[o * nls + q], yy = xxi[o * nls + q];
                    double* row = pair_ll.data() + (static_cast<size_t>(r) * nl + q) * Gm;
                    const bool obs_c = std::isfinite(e[q]), obs_o = std::isfinite(eo);
                    // the two items alone in this layer (zero where one has no observation)
                    const double alone_c = obs_c ? -0.5 * dl[q] * std::log(1.0 + e[q]) - xc[q] / (2.0 * (1.0 + e[q])) : 0.0;
                    const double alone_o = obs_o ? -0.5 * dl[q] * std::log(1.0 + eo) - yy / (2.0 * (1.0 + eo)) : 0.0;
                    if (obs_c && obs_o) {
                        double xy = dotl(xo, x, q), s1 = 1.0 + e[q], s2 = 1.0 + eo;
                        for (int t = 0; t < Gm; ++t) {
                            double mu = pg.mu[t], det = s1 * s2 - mu * mu;
                            row[t] = -0.5 * dl[q] * std::log(det) - (s2 * xc[q] - 2.0 * mu * xy + s1 * yy) / (2.0 * det) + pg.logw[t];
                        }
                    } else {
                        // one of them is unobserved here: the pair is the observed one alone
                        for (int t = 0; t < Gm; ++t) row[t] = alone_c + alone_o + pg.logw[t];
                    }
                    ev_pair += lse(row, Gm);
                    ev_o += alone_o;
                }
                lp.push_back(pri + ev_pair - ev_o);
                kind.push_back(3); tgt.push_back(r);
            }
        }
        int pick = draw_log(lp);
        int k = kind[pick];
        if (k == 0) {
            mem[c] = -1;
            for (int q = 0; q < nl; ++q) ld[c * nls + q] = 0.0;
            continue;
        }
        if (k == 1) {
            int g = tgt[pick];
            if (count_mode) {
                for (int q = 0; q < nl; ++q) {
                    double lw_off, lw_on;
                    count_lw(g, q, &lw_off, &lw_on);
                    join_grid(g, q, true);
                    double two[2] = {lw_off + alone_ev(q), lw_on + lse(grid_lp)};
                    a_new[q] = draw_log(two, 2) == 0 ? 0.0 : ag[draw_log(grid_lp)];
                }
            } else if (!use_spike) {
                for (int q = 0; q < nl; ++q) { join_grid(g, q, false); a_new[q] = ag[draw_log(grid_lp)]; }
            } else {
                // each layer from its own posterior over {zero, grid}; a draw
                // of all zeros is outside the support and is repeated
                bool all_zero = true;
                while (all_zero) {
                    for (int q = 0; q < nl; ++q) {
                        join_grid(g, q, true);
                        double two[2] = {e0[q], l_slab + lse(grid_lp)};
                        if (draw_log(two, 2) == 0) a_new[q] = 0.0;
                        else { a_new[q] = ag[draw_log(grid_lp)]; all_zero = false; }
                    }
                }
            }
            add_to(g, c, a_new.data());
        } else if (k == 2) {
            int g = alloc();
            if (count_mode) {
                // a lone item: active or not with probability one half per layer
                for (int q = 0; q < nl; ++q) a_new[q] = R::unif_rand() < 0.5 ? 0.0 : ag[rand_index(G)];
            } else if (!use_spike) {
                for (int q = 0; q < nl; ++q) a_new[q] = ag[rand_index(G)];
            } else {
                // from the prior: the loadings of a lone item do not matter
                bool all_zero = true;
                while (all_zero) {
                    for (int q = 0; q < nl; ++q) {
                        if (R::unif_rand() < spike) a_new[q] = 0.0;
                        else { a_new[q] = ag[rand_index(G)]; all_zero = false; }
                    }
                }
            }
            add_to(g, c, a_new.data());
        } else {
            int r = tgt[pick], o = roots_o[r];
            for (int q = 0; q < nl; ++q) {
                int im = draw_log(pair_ll.data() + (static_cast<size_t>(r) * nl + q) * Gm, Gm);
                const auto& prs = pg.pairs[im];
                auto pr = prs[rand_index(static_cast<int>(prs.size()))];
                a_new[q] = ag[pr.first]; a_oth[q] = a_free[pr.second];
            }
            int g = alloc();
            add_to(g, c, a_new.data());
            add_to(g, o, a_oth.data());
        }
    }
}

// Items of a level as seen by the merge-split move: genes at level 0,
// free nodes of the level below (with their subtree observation) above.
struct Items {
    std::vector<int> ids;
    std::vector<const double*> x;   // by slot
    std::vector<double> xx, ee, buf;   // xx, ee: slot x nl
    int* mem = nullptr; double* ld = nullptr;   // ld: slot x nl
};

Items make_items(State& st, int h) {
    Items it;
    const int d = st.d, nl = st.nl;
    const size_t nls = static_cast<size_t>(nl);
    if (h == 0) {
        it.ids.resize(st.N);
        std::iota(it.ids.begin(), it.ids.end(), 0);
        it.x.resize(st.N);
        for (int j = 0; j < st.N; ++j) it.x[j] = st.zrow(j);
        it.xx = st.xx; it.ee.assign(static_cast<size_t>(st.N) * nl, 0.0);
        it.mem = st.g0.data(); it.ld = st.lam.data();
    } else {
        Level& pv = st.lev[h - 1];
        const int ns = pv.cap();
        it.buf.assign(static_cast<size_t>(ns) * d, 0.0);
        it.x.assign(ns, nullptr); it.xx.assign(static_cast<size_t>(ns) * nl, 0.0); it.ee.assign(static_cast<size_t>(ns) * nl, 0.0);
        for (int c = 0; c < ns; ++c) {
            if (!pv.alive[c] || pv.size[c] < 2) continue;
            it.ids.push_back(c);
            double* xr = it.buf.data() + static_cast<size_t>(c) * d;
            const double* H = pv.Hc.data() + static_cast<size_t>(c) * d;
            for (int q = 0; q < nl; ++q) {
                double pc = pv.Pc[c * nls + q];
                if (!(pc > 0.0)) {   // no observation in this layer
                    it.ee[c * nls + q] = std::numeric_limits<double>::infinity();
                    continue;
                }
                for (int k = st.lo[q]; k < st.lo[q] + st.dl[q]; ++k) xr[k] = H[k] / pc;
                it.ee[c * nls + q] = 1.0 / pc; it.xx[c * nls + q] = st.sql(xr, q);
            }
            it.x[c] = xr;
        }
        it.mem = pv.parent.data(); it.ld = pv.a.data();
    }
    return it;
}

// Log marginal of a group's items (loadings `a`, idx x nl) with its latent
// integrated out, given the parent prior (h0, p0 per layer).
double group_logM(const State& st, const Items& it, const std::vector<int>& idx, const std::vector<double>& a,
                  const double* h0, const double* p0) {
    const int d = st.d, nl = st.nl;
    const size_t nls = static_cast<size_t>(nl);
    std::vector<double> H(h0, h0 + d);
    double out = 0.0;
    for (int q = 0; q < nl; ++q) {
        const int dq = st.dl[q];
        double P = p0[q], s = 0.0;
        for (size_t t = 0; t < idx.size(); ++t) {
            int c = idx[t];
            double at = a[t * nls + q];
            if (!std::isfinite(it.ee[c * nls + q])) continue;   // no observation in this layer
            double s2 = 1.0 - at * at + it.ee[c * nls + q];
            const double* x = it.x[c];
            s += -0.5 * dq * std::log(s2) - it.xx[c * nls + q] / (2.0 * s2);
            P += at * at / s2;
            for (int k = st.lo[q]; k < st.lo[q] + dq; ++k) H[k] += (at / s2) * x[k];
        }
        double hh0 = st.sql(h0, q);
        out += s + 0.5 * dq * std::log(p0[q]) - hh0 / (2.0 * p0[q]) - 0.5 * dq * std::log(P) + st.sql(H.data(), q) / (2.0 * P);
    }
    return out;
}

// Partition prior terms of one level that a split or merge changes: the
// partition of its items and the root indicators of groups with >= 2
// children.
double level_prior(const std::vector<int>& sizes, const std::vector<char>& root, bool has_up) {
    double n = 0, slg = 0; int Bf = 0, Rf = 0;
    for (size_t i = 0; i < sizes.size(); ++i) {
        n += sizes[i]; slg += std::lgamma(sizes[i] + 1.0);
        if (sizes[i] >= 2) { Bf++; if (root[i]) Rf++; }
    }
    double t = t_part(n, static_cast<double>(sizes.size()), slg);
    if (has_up) t += t_root(Bf, Rf);
    return t;
}

// Sequential allocation of `ord` (anchors first: ord[0] -> side 0, ord[1]
// -> side 1 when two sides). An item takes a side with probability
// proportional to the side's size times its evidence summed over the grid
// in every layer, then one loading per layer given the side. With fixed_*
// given, computes the probability of reproducing them instead of drawing.
// `a` is ord x nl.
struct SeqAlloc { std::vector<int> side; std::vector<double> a; double lq = 0.0; };

// With `use_spike`, a layer's loading is zero with weight `spike` or on
// the grid with the rest: the grid gets one more point, index Gs, for zero.
// Proposals in which an item is zero in every layer are outside the support;
// the caller rejects them.
SeqAlloc seq_alloc(const State& st, const Items& it, const std::vector<double>& ag,
                   const std::vector<int>& ord, int n_anchor, bool two,
                   const std::vector<const double*>& h0s, const std::vector<const double*>& p0s,
                   const std::vector<int>* fixed_side, const std::vector<double>* fixed_a,
                   bool use_spike = false) {
    const int d = st.d, nl = st.nl;
    const size_t nls = static_cast<size_t>(nl);
    const int Gs = static_cast<int>(ag.size());
    const int G = Gs + (use_spike ? 1 : 0);
    const double lw = use_spike ? std::log1p(-st.spike) - std::log(static_cast<double>(Gs))
                                : -std::log(static_cast<double>(Gs));
    const double lw0 = use_spike ? std::log(st.spike) : 0.0;
    auto grid_value = [&](int i) { return i < Gs ? ag[i] : 0.0; };
    const int ns = two ? 2 : 1;
    std::vector<std::vector<double>> H(ns);
    std::vector<double> P(static_cast<size_t>(ns) * nl), HHs(static_cast<size_t>(ns) * nl);
    std::vector<int> n(ns, 0);
    for (int s = 0; s < ns; ++s) {
        H[s].assign(h0s[s], h0s[s] + d);
        for (int q = 0; q < nl; ++q) { P[s * nls + q] = p0s[s][q]; HHs[s * nls + q] = st.sql(H[s].data(), q); }
    }
    SeqAlloc out;
    std::vector<double> w(static_cast<size_t>(ns) * nl * G), zq(static_cast<size_t>(ns) * nl), score(ns);
    std::vector<int> ia(nl);
    // a zero loading is the spike point: std::find returns the end, index Gs
    auto grid_index = [&](double v) { return static_cast<int>(std::find(ag.begin(), ag.end(), v) - ag.begin()); };
    for (size_t t = 0; t < ord.size(); ++t) {
        int k = ord[t];
        const double* x = it.x[k];
        for (int s = 0; s < ns; ++s) for (int q = 0; q < nl; ++q) {
            double Ps = P[s * nls + q];
            double xm = st.dotl(H[s].data(), x, q) / Ps, mm = HHs[s * nls + q] / (Ps * Ps), v = 1.0 / Ps;
            double* row = w.data() + (s * nls + q) * G;
            if (!std::isfinite(it.ee[k * nls + q])) {
                // no observation in this layer: the loading keeps its prior
                for (int g = 0; g < Gs; ++g) row[g] = lw;
                if (use_spike) row[Gs] = lw0;
                continue;
            }
            for (int g = 0; g < Gs; ++g) row[g] = ev_one(it.xx[k * nls + q], xm, mm, v, it.ee[k * nls + q], ag[g], st.dl[q]) + lw;
            if (use_spike) row[Gs] = ev_one(it.xx[k * nls + q], xm, mm, v, it.ee[k * nls + q], 0.0, st.dl[q]) + lw0;
        }
        const bool anchor = static_cast<int>(t) < n_anchor;
        int s_sel;
        if (nl == 1) {
            // one layer: side and loading drawn together (the original
            // order of random draws)
            if (anchor) {
                s_sel = two ? static_cast<int>(t) : 0;
                double* row = w.data() + static_cast<size_t>(s_sel) * G;
                double z = lse(row, G);
                ia[0] = fixed_a ? grid_index((*fixed_a)[t]) : draw_log(row, G);
                out.lq += row[ia[0]] - z;
            } else {
                if (two) for (int s = 0; s < ns; ++s) for (int g = 0; g < G; ++g) w[static_cast<size_t>(s) * G + g] += std::log(std::max(n[s], 1));
                double z = lse(w);
                if (fixed_a) {
                    s_sel = fixed_side ? (*fixed_side)[t] : 0;
                    ia[0] = grid_index((*fixed_a)[t]);
                } else {
                    int o = draw_log(w);
                    s_sel = o / G; ia[0] = o % G;
                }
                out.lq += w[static_cast<size_t>(s_sel) * G + ia[0]] - z;
            }
        } else {
            for (int s = 0; s < ns; ++s) {
                score[s] = (two && !anchor) ? std::log(std::max(n[s], 1)) : 0.0;
                for (int q = 0; q < nl; ++q) {
                    zq[s * nls + q] = lse(w.data() + (s * nls + q) * G, G);
                    score[s] += zq[s * nls + q];
                }
            }
            if (anchor) {
                s_sel = two ? static_cast<int>(t) : 0;
            } else {
                if (fixed_a) s_sel = fixed_side ? (*fixed_side)[t] : 0;
                else s_sel = draw_log(score);
                out.lq += score[s_sel] - lse(score);
            }
            for (int q = 0; q < nl; ++q) {
                const double* row = w.data() + (s_sel * nls + q) * G;
                ia[q] = fixed_a ? grid_index((*fixed_a)[t * nls + q]) : draw_log(row, G);
                out.lq += row[ia[q]] - zq[s_sel * nls + q];
            }
        }
        for (int q = 0; q < nl; ++q) {
            double a = grid_value(ia[q]);
            out.a.push_back(a);
            if (!std::isfinite(it.ee[k * nls + q])) continue;
            double s2 = 1.0 - a * a + it.ee[k * nls + q];
            for (int c = st.lo[q]; c < st.lo[q] + st.dl[q]; ++c) H[s_sel][c] += (a / s2) * x[c];
            P[s_sel * nls + q] += a * a / s2;
            HHs[s_sel * nls + q] = st.sql(H[s_sel].data(), q);
        }
        n[s_sel]++;
        out.side.push_back(s_sel);
    }
    return out;
}

// Sufficient statistics of a set of items with loadings `a` (idx x nl),
// before any prior on the group's latent: per layer the constant `s`, the
// precision `P`, and the d-vector `H`.
struct GStats { std::vector<double> H, P, s; };

GStats group_stats(const State& st, const Items& it, const std::vector<int>& idx, const std::vector<double>& a) {
    const int d = st.d, nl = st.nl;
    const size_t nls = static_cast<size_t>(nl);
    GStats gs;
    gs.H.assign(d, 0.0); gs.P.assign(nl, 0.0); gs.s.assign(nl, 0.0);
    for (int q = 0; q < nl; ++q) {
        const int dq = st.dl[q];
        for (size_t t = 0; t < idx.size(); ++t) {
            int c = idx[t];
            double at = a[t * nls + q];
            if (!std::isfinite(it.ee[c * nls + q])) continue;   // no observation in this layer
            double s2 = 1.0 - at * at + it.ee[c * nls + q];
            const double* x = it.x[c];
            gs.s[q] += -0.5 * dq * std::log(s2) - it.xx[c * nls + q] / (2.0 * s2);
            gs.P[q] += at * at / s2;
            for (int k = st.lo[q]; k < st.lo[q] + dq; ++k) gs.H[k] += (at / s2) * x[k];
        }
    }
    return gs;
}

// Log marginal of a group as a child of a parent with latent `y`, with the
// group's own latent integrated out and its loading on the parent summed
// over the grid (uniform prior), one loading per layer. With `a_draw`, also
// draws those loadings from their posterior.
double logM_child(const State& st, const GStats& gs, const double* y, const std::vector<double>& ag, double* a_draw) {
    const int nl = st.nl, G = static_cast<int>(ag.size());
    const double lw = -std::log(static_cast<double>(G));
    std::vector<double> lp(G);
    double out = 0.0;
    for (int q = 0; q < nl; ++q) {
        const int dq = st.dl[q];
        const double yy = st.sql(y, q), yH = st.dotl(y, gs.H.data(), q), HH = st.sql(gs.H.data(), q);
        for (int t = 0; t < G; ++t) {
            double a = ag[t], s0 = 1.0 - a * a, p0 = 1.0 / s0, c = a / s0, P = p0 + gs.P[q];
            double hh0 = c * c * yy, sqH = hh0 + 2.0 * c * yH + HH;
            lp[t] = gs.s[q] + 0.5 * dq * std::log(p0) - hh0 / (2.0 * p0) - 0.5 * dq * std::log(P) + sqH / (2.0 * P) + lw;
        }
        out += lse(lp);
        if (a_draw) a_draw[q] = ag[draw_log(lp)];
    }
    return out;
}

// Merge, split and reshuffle moves at level h, by sequential allocation
// (Dahl 2003) with loadings proposed with the allocation.
//
// Pair: an item i drawn uniformly and a second item j drawn from a kernel
// that does not depend on the state (at the genes, half of the time one of
// i's most correlated genes, otherwise any other gene; above the genes, any
// other item). The same ordered pair is the reverse move's pair, so the
// kernel cancels in every ratio. Items without a group are left alone.
//
// - i and j in the same group: split it, i and j anchoring the two parts.
//   The part with i keeps the group's parent and loading. The part with j
//   becomes a root or a child of any group of the level above, drawn in
//   proportion to its marginal likelihood there (its loading on the parent
//   summed out, then drawn).
// - different groups, half of the time: merge the group of j into the group
//   of i, whatever the parent of the group of j. A parent keeps at least
//   two children.
// - different groups, the other half: reshuffle. The items of both groups
//   are reallocated between them; each group keeps its parent and loading.
//
// A group with a parent keeps at least two items, and above the genes every
// group does. A split or merge changes the number of children of a parent,
// so the partition prior of the level above enters the ratio.
void State::split_merge(int h, int n_prop) {
    Level& lv = lev[h];
    const bool has_up = h < L - 1;
    const std::vector<double>& ag = (h == 0) ? a_gene : a_free;
    const int min_size = (h == 0) ? 1 : 2;
    const double l_half = std::log(0.5);
    Items it = make_items(*this, h);
    const int n_items = static_cast<int>(it.ids.size());
    if (n_items < 2) return;
    int* mem = it.mem; double* ld = it.ld;
    const size_t nls = static_cast<size_t>(nl);
    std::vector<double> h0g(d), p0g(nl), h0j(d), p0j(nl), zero(d, 0.0), one(nl, 1.0), a_par(nl);
    // loadings of the listed items, items x nl
    auto loadings_of = [&](const std::vector<int>& idx) {
        std::vector<double> a;
        a.reserve(idx.size() * nls);
        for (int m : idx) for (int q = 0; q < nl; ++q) a.push_back(ld[m * nls + q]);
        return a;
    };
    // item-level spike: prior of a set of loadings (the constant of the
    // not-all-zero condition is the same for every item and cancels), and
    // whether some item is zero in every layer
    const bool use_spike = (h == 0) && spk();
    const bool count_mode = use_spike && count_prior;
    const double lp_zero = use_spike ? std::log(spike) : 0.0;
    const double lp_grid = use_spike ? std::log1p(-spike) - std::log(static_cast<double>(ag.size())) : 0.0;
    // prior of the loadings of one group (items x nl). Fixed spike: a term
    // per loading. Count prior: the group's activity pattern per layer, and
    // 1 / G for every non-zero loading.
    auto loading_prior = [&](const std::vector<double>& a) {
        if (!use_spike) return 0.0;
        double s = 0.0;
        if (!count_mode) {
            for (double v : a) s += (v == 0.0) ? lp_zero : lp_grid;
            return s;
        }
        const int n = static_cast<int>(a.size() / nls);
        for (int q = 0; q < nl; ++q) {
            int k = 0;
            for (int t = 0; t < n; ++t) if (a[t * nls + q] != 0.0) k++;
            s += pattern_lp(n, k) - k * std::log(static_cast<double>(ag.size()));
        }
        return s;
    };
    auto has_all_zero = [&](const std::vector<double>& a) {
        if (!use_spike || count_mode) return false;
        for (size_t t = 0; t * nls < a.size(); ++t) {
            bool z = true;
            for (int q = 0; q < nl; ++q) if (a[t * nls + q] != 0.0) { z = false; break; }
            if (z) return true;
        }
        return false;
    };
    auto set_loadings = [&](const std::vector<int>& idx, const std::vector<double>& a) {
        for (size_t t = 0; t < idx.size(); ++t) for (int q = 0; q < nl; ++q) ld[idx[t] * nls + q] = a[t * nls + q];
    };
    // partition prior of the level above when parent `par` has `delta` more
    // children than now (its groups' sizes are their numbers of children)
    auto upper_prior = [&](int par, int delta) {
        const Level& uv = lev[h + 1];
        std::vector<int> cnt(uv.cap(), 0);
        for (int g = 0; g < lv.cap(); ++g) if (lv.alive[g] && lv.parent[g] >= 0) cnt[lv.parent[g]]++;
        cnt[par] += delta;
        std::vector<int> sz; std::vector<char> rt;
        for (int g = 0; g < uv.cap(); ++g) if (cnt[g] > 0) { sz.push_back(cnt[g]); rt.push_back(h + 1 == L - 1 || uv.parent[g] < 0); }
        return level_prior(sz, rt, h + 1 < L - 1);
    };
    auto n_children = [&](int par) {
        int n = 0;
        for (int g = 0; g < lv.cap(); ++g) if (lv.alive[g] && lv.parent[g] == par) n++;
        return n;
    };
    // where the part with j may hang: a root (-1), or, with at least two
    // items, any group of the level above; `w` is its log marginal there
    auto parent_weights = [&](const GStats& gs, const std::vector<int>& idx, const std::vector<double>& a,
                              std::vector<int>& cand, std::vector<double>& w) {
        cand.assign(1, -1);
        w.assign(1, group_logM(*this, it, idx, a, zero.data(), one.data()));
        if (!has_up || idx.size() < 2) return;
        const Level& uv = lev[h + 1];
        std::vector<char> used(uv.cap(), 0);
        for (int g = 0; g < lv.cap(); ++g) if (lv.alive[g] && lv.parent[g] >= 0) used[lv.parent[g]] = 1;
        for (int g = 0; g < uv.cap(); ++g) if (used[g]) {
            cand.push_back(g);
            w.push_back(logM_child(*this, gs, uv.Y.data() + static_cast<size_t>(g) * d, a_free, nullptr));
        }
    };
    std::vector<int> cand; std::vector<double> wpar;
    auto shuffle_tail = [&](std::vector<int>& ord) {
        for (int t = static_cast<int>(ord.size()) - 1; t > 2; --t) std::swap(ord[t], ord[2 + rand_index(t - 1)]);
    };
    std::vector<int> gl, sizes; std::vector<char> root;
    int& n_split = (h == 0) ? sm_split : sm_split_up;
    int& n_merge = (h == 0) ? sm_merge : sm_merge_up;
    int& n_resh = (h == 0) ? sm_reshuffle : sm_reshuffle_up;
    for (int iter = 0; iter < n_prop; ++iter) {
        const int ii = rand_index(n_items);
        int jj;
        if (h == 0 && nb_k > 0 && R::unif_rand() < 0.5) {
            jj = (*nb)[static_cast<size_t>(ii) * nb_k + rand_index(nb_k)];
        } else {
            jj = rand_index(n_items - 1);
            if (jj >= ii) jj++;
        }
        const int i = it.ids[ii], j = it.ids[jj];
        const int gi = mem[i], gj = mem[j];
        if (gi < 0 || gj < 0) continue;
        gl.clear(); sizes.clear(); root.clear();
        for (int g = 0; g < lv.cap(); ++g) if (lv.alive[g]) { gl.push_back(g); sizes.push_back(lv.size[g]); root.push_back(lv.parent[g] < 0); }
        const double base_prior = level_prior(sizes, root, has_up);
        parent_prior(h, gi, h0g.data(), p0g.data());
        const int ki = static_cast<int>(std::find(gl.begin(), gl.end(), gi) - gl.begin());
        const int par_i = has_up ? lv.parent[gi] : -1;
        // the part with j is allocated as if it shared the parent of the group of i
        const double* h1 = par_i >= 0 ? h0g.data() : zero.data();
        const double* p1 = par_i >= 0 ? p0g.data() : one.data();
        if (gi == gj) {
            // ---- split
            std::vector<int> ord = {i, j};
            for (int c : it.ids) if (mem[c] == gi && c != i && c != j) ord.push_back(c);
            const int n_g = static_cast<int>(ord.size());
            if (n_g < 2 * min_size) continue;
            if (h == 0) sm_try_split++;
            shuffle_tail(ord);
            SeqAlloc sa = seq_alloc(*this, it, ag, ord, 2, true, {h0g.data(), h1}, {p0g.data(), p1}, nullptr, nullptr, use_spike);
            if (has_all_zero(sa.a)) continue;
            std::vector<int> S1, S2; std::vector<double> a1, a2;
            for (size_t t = 0; t < ord.size(); ++t) {
                (sa.side[t] == 0 ? S1 : S2).push_back(ord[t]);
                for (int q = 0; q < nl; ++q) (sa.side[t] == 0 ? a1 : a2).push_back(sa.a[t * nls + q]);
            }
            if (static_cast<int>(S1.size()) < min_size || static_cast<int>(S2.size()) < min_size) continue;
            if (S1.size() == 1 && par_i >= 0) continue;
            std::vector<double> a_old = loadings_of(ord);
            SeqAlloc ma = seq_alloc(*this, it, ag, ord, 2, false, {h0g.data()}, {p0g.data()}, nullptr, &a_old, use_spike);
            double lM_old = group_logM(*this, it, ord, a_old, h0g.data(), p0g.data()) + loading_prior(a_old);
            GStats gs2 = group_stats(*this, it, S2, a2);
            parent_weights(gs2, S2, a2, cand, wpar);
            const int pick = draw_log(wpar);
            const int par_new = cand[pick];
            const double ltype = wpar[pick] - lse(wpar);
            double lM_new = group_logM(*this, it, S1, a1, h0g.data(), p0g.data()) + loading_prior(a1) + loading_prior(a2) + wpar[pick];
            std::vector<int> sz_new; std::vector<char> rt_new;
            for (size_t q = 0; q < gl.size(); ++q) if (static_cast<int>(q) != ki) { sz_new.push_back(sizes[q]); rt_new.push_back(root[q]); }
            sz_new.push_back(static_cast<int>(S1.size())); rt_new.push_back(root[ki]);
            sz_new.push_back(static_cast<int>(S2.size())); rt_new.push_back(par_new < 0);
            double lp_new = -level_prior(sz_new, rt_new, has_up);
            if (par_new >= 0) lp_new += upper_prior(par_new, 0) - upper_prior(par_new, 1);
            double logA = (lM_new + lp_new) - (lM_old - base_prior) + (ma.lq + l_half) - (sa.lq + ltype);
            if (std::log(R::unif_rand()) < logA) {
                n_split++;
                int gn = -1;
                for (int g = 0; g < lv.cap(); ++g) if (!lv.alive[g]) { gn = g; break; }
                if (gn < 0) { gn = lv.cap(); lv.grow(std::max(16, lv.cap())); }
                lv.alive[gn] = 1; lv.parent[gn] = -1;
                for (int q = 0; q < nl; ++q) lv.a[gn * nls + q] = 0.0;
                if (par_new >= 0) {
                    logM_child(*this, gs2, lev[h + 1].Y.data() + static_cast<size_t>(par_new) * d, a_free, a_par.data());
                    lv.parent[gn] = par_new;
                    for (int q = 0; q < nl; ++q) lv.a[gn * nls + q] = a_par[q];
                }
                lv.size[gi] = static_cast<int>(S1.size()); lv.size[gn] = static_cast<int>(S2.size());
                for (int m : S2) mem[m] = gn;
                set_loadings(ord, sa.a);
            }
            continue;
        }
        std::vector<int> M1, M2;
        for (int c : it.ids) { if (mem[c] == gi) M1.push_back(c); else if (mem[c] == gj) M2.push_back(c); }
        std::vector<int> ord = {i, j};
        for (int m : M1) if (m != i) ord.push_back(m);
        for (int m : M2) if (m != j) ord.push_back(m);
        const int kj = static_cast<int>(std::find(gl.begin(), gl.end(), gj) - gl.begin());
        const int par_j = has_up ? lv.parent[gj] : -1;
        std::vector<int> side_now;
        if (R::unif_rand() < 0.5) {
            // ---- merge the group of j into the group of i
            if (par_j >= 0 && n_children(par_j) < 3) continue;
            if (h == 0) sm_try_merge++;
            shuffle_tail(ord);
            SeqAlloc ma = seq_alloc(*this, it, ag, ord, 2, false, {h0g.data()}, {p0g.data()}, nullptr, nullptr, use_spike);
            if (has_all_zero(ma.a)) continue;
            for (int m : ord) side_now.push_back(mem[m] == gi ? 0 : 1);
            std::vector<double> a_now = loadings_of(ord);
            SeqAlloc sa = seq_alloc(*this, it, ag, ord, 2, true, {h0g.data(), h1}, {p0g.data(), p1}, &side_now, &a_now, use_spike);
            std::vector<double> a1 = loadings_of(M1), a2 = loadings_of(M2);
            parent_weights(group_stats(*this, it, M2, a2), M2, a2, cand, wpar);
            const int at_j = static_cast<int>(std::find(cand.begin(), cand.end(), par_j) - cand.begin());
            const double ltype = wpar[at_j] - lse(wpar);
            double lM_old = group_logM(*this, it, M1, a1, h0g.data(), p0g.data()) + loading_prior(a1) + loading_prior(a2) + wpar[at_j];
            double lM_new = group_logM(*this, it, ord, ma.a, h0g.data(), p0g.data()) + loading_prior(ma.a);
            std::vector<int> sz_new; std::vector<char> rt_new;
            for (size_t q = 0; q < gl.size(); ++q) if (static_cast<int>(q) != ki && static_cast<int>(q) != kj) { sz_new.push_back(sizes[q]); rt_new.push_back(root[q]); }
            const int n_merged = static_cast<int>(M1.size() + M2.size());
            sz_new.push_back(n_merged); rt_new.push_back(root[ki]);
            double lp_new = -level_prior(sz_new, rt_new, has_up);
            if (par_j >= 0) lp_new += upper_prior(par_j, 0) - upper_prior(par_j, -1);
            double logA = (lM_new + lp_new) - (lM_old - base_prior) + (sa.lq + ltype) - (ma.lq + l_half);
            if (std::log(R::unif_rand()) < logA) {
                n_merge++;
                for (int m : M2) mem[m] = gi;
                set_loadings(ord, ma.a);
                lv.size[gi] = n_merged; lv.size[gj] = 0; lv.alive[gj] = 0; lv.parent[gj] = -1;
                for (int q = 0; q < nl; ++q) lv.a[gj * nls + q] = 0.0;
            }
        } else {
            // ---- reshuffle the items of the two groups
            if (h == 0) sm_try_reshuffle++;
            parent_prior(h, gj, h0j.data(), p0j.data());
            shuffle_tail(ord);
            SeqAlloc fw = seq_alloc(*this, it, ag, ord, 2, true, {h0g.data(), h0j.data()}, {p0g.data(), p0j.data()}, nullptr, nullptr, use_spike);
            if (has_all_zero(fw.a)) continue;
            std::vector<int> S1, S2; std::vector<double> b1, b2;
            for (size_t t = 0; t < ord.size(); ++t) {
                (fw.side[t] == 0 ? S1 : S2).push_back(ord[t]);
                for (int q = 0; q < nl; ++q) (fw.side[t] == 0 ? b1 : b2).push_back(fw.a[t * nls + q]);
            }
            if (static_cast<int>(S1.size()) < min_size || static_cast<int>(S2.size()) < min_size) continue;
            if (S1.size() == 1 && par_i >= 0) continue;
            if (S2.size() == 1 && par_j >= 0) continue;
            for (int m : ord) side_now.push_back(mem[m] == gi ? 0 : 1);
            std::vector<double> a_now = loadings_of(ord);
            SeqAlloc rv = seq_alloc(*this, it, ag, ord, 2, true, {h0g.data(), h0j.data()}, {p0g.data(), p0j.data()}, &side_now, &a_now, use_spike);
            std::vector<double> a1 = loadings_of(M1), a2 = loadings_of(M2);
            double lM_old = group_logM(*this, it, M1, a1, h0g.data(), p0g.data()) + group_logM(*this, it, M2, a2, h0j.data(), p0j.data()) +
                loading_prior(a1) + loading_prior(a2);
            double lM_new = group_logM(*this, it, S1, b1, h0g.data(), p0g.data()) + group_logM(*this, it, S2, b2, h0j.data(), p0j.data()) +
                loading_prior(b1) + loading_prior(b2);
            std::vector<int> sz_new(sizes);
            sz_new[ki] = static_cast<int>(S1.size()); sz_new[kj] = static_cast<int>(S2.size());
            double lp_new = -level_prior(sz_new, root, has_up);
            double logA = (lM_new + lp_new) - (lM_old - base_prior) + rv.lq - fw.lq;
            if (std::log(R::unif_rand()) < logA) {
                bool changed = false;
                for (size_t t = 0; t < ord.size(); ++t) if (fw.side[t] != side_now[t]) { changed = true; break; }
                if (changed) n_resh++;
                for (int m : S1) mem[m] = gi;
                for (int m : S2) mem[m] = gj;
                set_loadings(ord, fw.a);
                lv.size[gi] = static_cast<int>(S1.size()); lv.size[gj] = static_cast<int>(S2.size());
            }
        }
    }
}

// Log p(Z | tree, loadings) with every latent integrated out (dropping
// -N d / 2 log 2 pi), and the log prior of the tree and of the loadings.
// Needs recompute() first.
void log_joint(const State& st, double* ll, double* lpr) {
    const int N = st.N, nl = st.nl, L = st.L;
    const size_t nls = static_cast<size_t>(nl);
    const double lG = std::log(static_cast<double>(st.a_gene.size()));
    double out = 0.0, pr = 0.0;
    for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q) {
        double a = st.lam[j * nls + q], den = 1.0 - a * a;
        out += -0.5 * st.dl[q] * std::log(den) - st.xx[j * nls + q] / (2.0 * den);
    }
    // item loadings
    if (!st.spk()) {
        pr -= static_cast<double>(N) * nl * lG;
    } else if (st.count_prior) {
        const Level& lv = st.lev[0];
        std::vector<int> n(lv.cap(), 0), k(static_cast<size_t>(lv.cap()) * nl, 0);
        for (int j = 0; j < N; ++j) {
            n[st.g0[j]]++;
            for (int q = 0; q < nl; ++q) if (st.lam[j * nls + q] != 0.0) k[st.g0[j] * nls + q]++;
        }
        for (int g = 0; g < lv.cap(); ++g) if (n[g] > 0) for (int q = 0; q < nl; ++q)
            pr += State::pattern_lp(n[g], k[g * nls + q]) - k[g * nls + q] * lG;
    } else {
        for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q)
            pr += st.lam[j * nls + q] == 0.0 ? std::log(st.spike) : std::log1p(-st.spike) - lG;
        pr -= N * std::log1p(-std::pow(st.spike, nl));
    }
    for (int h = 0; h < L; ++h) {
        const Level& lv = st.lev[h];
        std::vector<int> sizes; std::vector<char> root;
        int n_child = 0;
        for (int g = 0; g < lv.cap(); ++g) {
            if (!lv.alive[g]) continue;
            const bool has_par = h < L - 1 && lv.parent[g] >= 0;
            sizes.push_back(lv.size[g]); root.push_back(!has_par);
            if (has_par) n_child++;
            const double* H = lv.Hc.data() + static_cast<size_t>(g) * st.d;
            for (int q = 0; q < nl; ++q) {
                double Pc = lv.Pc[g * nls + q];
                if (!(Pc > 0.0)) continue;
                double a = has_par ? lv.a[g * nls + q] : 0.0, s0 = 1.0 - a * a, P = Pc + 1.0 / s0;
                out += -0.5 * st.dl[q] * std::log(s0 * P) + st.sql(H, q) / (2.0 * P);
            }
        }
        pr -= level_prior(sizes, root, h < L - 1);
        pr -= n_child * nl * std::log(static_cast<double>(st.a_free.size()));
    }
    *ll = out; *lpr = pr;
}

std::vector<double> make_grid(int G, bool positive) {
    std::vector<double> g(G);
    for (int i = 0; i < G; ++i) g[i] = positive ? (i + 0.5) / G : -1.0 + (2.0 * i + 1.0) / G;
    return g;
}

// The starting state: columns of Z grouped by layer (`lsz` per layer).
void init_state(State& st, const Rcpp::NumericMatrix& Z, const Rcpp::IntegerVector& lsz,
                const Rcpp::IntegerVector& init, int levels, int grid, bool positive, double spike, bool count_prior) {
    st.N = Z.nrow(); st.d = Z.ncol(); st.L = levels;
    const int N = st.N, d = st.d, L = st.L;
    st.nl = static_cast<int>(lsz.size());
    {
        int at = 0;
        for (int q = 0; q < st.nl; ++q) { st.lo.push_back(at); st.dl.push_back(lsz[q]); at += lsz[q]; }
    }
    const int nl = st.nl;
    const size_t nls = static_cast<size_t>(nl);
    st.spike = spike;
    st.count_prior = count_prior;
    // with the count prior, `spike` only sets the proposal weight of a zero
    // loading in the merge-split moves
    if (count_prior) st.spike = 0.5;
    st.Z.resize(static_cast<size_t>(N) * d);
    st.xx.assign(static_cast<size_t>(N) * nl, 0.0);
    for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q) for (int k = st.lo[q]; k < st.lo[q] + st.dl[q]; ++k) {
        double v = Z(j, k);
        st.Z[static_cast<size_t>(j) * d + k] = v;
        st.xx[j * nls + q] += v * v;
    }
    st.a_gene = make_grid(grid, positive);
    st.a_free = make_grid(grid, false);
    st.pg_free = make_product_grid(st.a_free, st.a_free);
    st.lev.resize(L);
    int B0 = 0;
    st.g0.resize(N);
    for (int j = 0; j < N; ++j) { st.g0[j] = init[j] - 1; B0 = std::max(B0, init[j]); }
    for (int h = 0; h < L; ++h) { st.lev[h].d = d; st.lev[h].nl = nl; st.lev[h].grow(h == 0 ? B0 + 32 : 32); }
    for (int j = 0; j < N; ++j) st.lev[0].alive[st.g0[j]] = 1;
    // loadings from the correlation with the group mean, per layer, snapped
    // to the grid
    st.lam.assign(static_cast<size_t>(N) * nl, 0.0);
    std::vector<double> m(static_cast<size_t>(B0) * d, 0.0);
    std::vector<int> n(B0, 0);
    for (int j = 0; j < N; ++j) { n[st.g0[j]]++; for (int k = 0; k < d; ++k) m[static_cast<size_t>(st.g0[j]) * d + k] += st.zrow(j)[k]; }
    for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q) {
        int g = st.g0[j];
        double r = 0.0;
        if (n[g] > 1) {
            const double* mg = m.data() + static_cast<size_t>(g) * d;
            double mm = st.sql(mg, q);
            if (mm > 0) r = st.dotl(st.zrow(j), mg, q) / std::sqrt(st.dl[q] * mm);
        }
        int best = 0;
        for (int t = 1; t < grid; ++t) if (std::fabs(st.a_gene[t] - r) < std::fabs(st.a_gene[best] - r)) best = t;
        st.lam[j * nls + q] = st.a_gene[best];
    }
}

// For every item, the k other items most correlated with it in some layer
// (by absolute value, or by signed value with positive loadings): the
// second anchors of the merge, split and reshuffle moves. N x k, row-major.
std::vector<int> make_neighbours(const State& st, int k, bool positive) {
    const int N = st.N, nl = st.nl;
    std::vector<int> nb(static_cast<size_t>(N) * k);
    std::vector<std::pair<double, int>> sc(N - 1);
    for (int i = 0; i < N; ++i) {
        if (i % 64 == 0) Rcpp::checkUserInterrupt();
        int at = 0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            double best = NBF_NEG_INF;
            for (int q = 0; q < nl; ++q) {
                double r = st.dotl(st.zrow(i), st.zrow(j), q) / st.dl[q];
                best = std::max(best, positive ? r : std::fabs(r));
            }
            sc[at++] = {-best, j};
        }
        std::partial_sort(sc.begin(), sc.begin() + k, sc.end());
        for (int t = 0; t < k; ++t) nb[static_cast<size_t>(i) * k + t] = sc[t].second;
    }
    return nb;
}

void sweep(State& st, int merge_split, int merge_split_upper) {
    st.skipped = st.sm_split = st.sm_merge = st.sm_try_split = st.sm_try_merge = 0;
    st.sm_split_up = st.sm_merge_up = 0;
    st.sm_reshuffle = st.sm_reshuffle_up = st.sm_try_reshuffle = 0;
    st.recompute();
    st.draw_latents();
    for (int h = 0; h < st.L; ++h) {
        st.recompute();
        st.move_level(h);
        if (h == 0 && merge_split > 0) st.split_merge(0, merge_split);
        if (h > 0 && merge_split_upper > 0) st.split_merge(h, merge_split_upper);
    }
}

} // namespace

// [[Rcpp::export]]
Rcpp::List cpp_block_factor_sample(Rcpp::NumericMatrix Z, Rcpp::IntegerVector init, int levels,
                                   int grid, bool positive, int sweeps, int burnin, int thin,
                                   int merge_split, int merge_split_upper, bool verbose,
                                   Rcpp::IntegerVector layer_sizes, double spike, bool count_prior) {
    const int N = Z.nrow(), d = Z.ncol(), L = levels;
    const int nl = layer_sizes.size();
    {
        int at = 0;
        for (int q = 0; q < nl; ++q) at += layer_sizes[q];
        if (nl < 1 || at != d) Rcpp::stop("layer_sizes must sum to ncol(Z)");
    }
    const size_t nls = static_cast<size_t>(nl);
    if (!(spike >= 0.0 && spike < 1.0)) Rcpp::stop("spike must be in [0, 1)");
    State st;
    init_state(st, Z, layer_sizes, init, levels, grid, positive, spike, count_prior);
    // second anchors of the merge, split and reshuffle moves
    const int nb_k = std::min(20, N - 1);
    std::vector<int> nb;
    if (merge_split > 0 && N > 2) {
        nb = make_neighbours(st, nb_k, positive);
        st.nb = &nb; st.nb_k = nb_k;
    }
    const int total = burnin + sweeps;
    const int n_keep = thin > 0 ? sweeps / thin : 0;
    Rcpp::IntegerMatrix trace(total, 2 * L + 13);
    Rcpp::NumericMatrix log_prob(total, 2);
    Rcpp::List samples(n_keep);
    int kept = 0;
    for (int s = 0; s < total; ++s) {
        Rcpp::checkUserInterrupt();
        sweep(st, merge_split, merge_split_upper);
        st.recompute();
        { double ll, lpr; log_joint(st, &ll, &lpr); log_prob(s, 0) = ll; log_prob(s, 1) = lpr; }
        // trace
        std::vector<int> sz(st.lev[0].cap(), 0);
        for (int j = 0; j < N; ++j) sz[st.g0[j]]++;
        int groups2 = 0, grouped = 0, largest = 0;
        for (int v : sz) { if (v >= 2) { groups2++; grouped += v; } largest = std::max(largest, v); }
        trace(s, 0) = s + 1;
        for (int h = 0; h < L; ++h) {
            int B = 0, R = 0;
            for (int g = 0; g < st.lev[h].cap(); ++g) if (st.lev[h].alive[g]) { B++; if (st.lev[h].parent[g] < 0) R++; }
            trace(s, 1 + h) = B; trace(s, 1 + L + h) = R;
        }
        trace(s, 1 + 2 * L) = groups2; trace(s, 2 + 2 * L) = grouped; trace(s, 3 + 2 * L) = largest;
        trace(s, 4 + 2 * L) = st.skipped; trace(s, 5 + 2 * L) = st.sm_split; trace(s, 6 + 2 * L) = st.sm_merge;
        trace(s, 7 + 2 * L) = st.sm_try_split + st.sm_try_merge;
        trace(s, 8 + 2 * L) = st.sm_split_up; trace(s, 9 + 2 * L) = st.sm_merge_up;
        trace(s, 10 + 2 * L) = st.sm_reshuffle; trace(s, 11 + 2 * L) = st.sm_try_reshuffle;
        trace(s, 12 + 2 * L) = st.sm_reshuffle_up;
        if (verbose && (s + 1) % 10 == 0) {
            Rcpp::Rcout << "  sweep " << s + 1 << ": B1=" << trace(s, 1) << " grouped=" << grouped << "\n";
        }
        if (s >= burnin && thin > 0 && (s - burnin + 1) % thin == 0 && kept < n_keep) {
            // ancestors per level: id (1-based) and the level reached
            Rcpp::IntegerMatrix anc(N, L), lvl(N, L);
            for (int j = 0; j < N; ++j) {
                int cur = st.g0[j], lv_at = 0;
                for (int h = 0; h < L; ++h) {
                    if (h > 0 && lv_at == h - 1) {
                        int par = st.lev[h - 1].parent[cur];
                        if (par >= 0) { cur = par; lv_at = h; }
                    }
                    anc(j, h) = cur + 1; lvl(j, h) = lv_at + 1;
                }
            }
            // item loadings of this sweep, one column per layer
            Rcpp::NumericMatrix lam_s(N, nl);
            for (int j = 0; j < N; ++j) for (int q = 0; q < nl; ++q) lam_s(j, q) = st.lam[j * nls + q];
            samples[kept++] = Rcpp::List::create(Rcpp::Named("id") = anc, Rcpp::Named("level") = lvl,
                                                 Rcpp::Named("loadings") = lam_s);
        }
    }
    Rcpp::CharacterVector cn(2 * L + 13);
    cn[0] = "sweep";
    for (int h = 0; h < L; ++h) { cn[1 + h] = "B" + std::to_string(h + 1); cn[1 + L + h] = "R" + std::to_string(h + 1); }
    cn[1 + 2 * L] = "groups2"; cn[2 + 2 * L] = "genes_grouped"; cn[3 + 2 * L] = "largest";
    cn[4 + 2 * L] = "skipped"; cn[5 + 2 * L] = "split"; cn[6 + 2 * L] = "merge"; cn[7 + 2 * L] = "tried_sm";
    cn[8 + 2 * L] = "split_upper"; cn[9 + 2 * L] = "merge_upper";
    cn[10 + 2 * L] = "reshuffle"; cn[11 + 2 * L] = "tried_reshuffle"; cn[12 + 2 * L] = "reshuffle_upper";
    Rcpp::colnames(trace) = cn;
    Rcpp::colnames(log_prob) = Rcpp::CharacterVector::create("log_lik", "log_prior");
    // final state
    Rcpp::List levs(L);
    for (int h = 0; h < L; ++h) {
        const Level& lv = st.lev[h];
        Rcpp::LogicalVector alive(lv.cap());
        Rcpp::IntegerVector parent(lv.cap());
        Rcpp::NumericMatrix a(lv.cap(), nl);
        for (int g = 0; g < lv.cap(); ++g) {
            alive[g] = lv.alive[g]; parent[g] = lv.parent[g] < 0 ? NA_INTEGER : lv.parent[g] + 1;
            for (int q = 0; q < nl; ++q) a(g, q) = lv.a[g * nls + q];
        }
        levs[h] = Rcpp::List::create(Rcpp::Named("alive") = alive, Rcpp::Named("parent") = parent, Rcpp::Named("a") = a);
    }
    Rcpp::IntegerVector g0(N); Rcpp::NumericMatrix lam(N, nl);
    for (int j = 0; j < N; ++j) { g0[j] = st.g0[j] + 1; for (int q = 0; q < nl; ++q) lam(j, q) = st.lam[j * nls + q]; }
    return Rcpp::List::create(Rcpp::Named("samples") = samples, Rcpp::Named("trace") = trace,
                              Rcpp::Named("blocks") = g0, Rcpp::Named("loadings") = lam,
                              Rcpp::Named("levels") = levs, Rcpp::Named("log_prob") = log_prob);
}
