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
// integrated out and the parent latents fixed, followed by merge-split
// moves by sequential allocation (Dahl 2003) with loadings proposed jointly
// (at every level; the move is `split_merge`).
// Every latent is Gaussian with isotropic covariance given the tree, so a
// node holds a scalar precision and a d-vector: memory O((N + B) d), a sweep
// O(N B d).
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
inline double sq(const double* a, int d) { return dot(a, a, d); }

// Log evidence (dropping -d/2 log 2 pi) of an item x (||x||^2 = xx,
// observation variance e) under N(a m, (1 - a^2 (1 - v) + e) I).
inline double ev_one(double xx, double xm, double mm, double v, double e, double a, int d) {
    double a2 = a * a;
    double s2 = 1.0 - a2 * (1.0 - v) + e;
    return -0.5 * d * std::log(s2) - (xx - 2.0 * a * xm + a2 * mm) / (2.0 * s2);
}

struct Level {
    int d = 0;
    std::vector<char> alive;
    std::vector<int> parent, size;
    std::vector<double> a, Pc, Hc, Y;
    int cap() const { return static_cast<int>(alive.size()); }
    void grow(int add) {
        int c = cap() + add;
        alive.resize(c, 0); parent.resize(c, -1); size.resize(c, 0);
        a.resize(c, 0.0); Pc.resize(c, 0.0);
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
    int N = 0, d = 0, L = 0;
    std::vector<double> Z, xx;      // row-major N x d
    std::vector<double> a_gene, a_free;
    std::vector<int> g0;            // level-1 group of each item
    std::vector<double> lam;
    std::vector<Level> lev;         // lev[0] = level 1 groups, ..., lev[L-1] = top
    ProductGrid pg_free;
    // per-sweep counters
    int skipped = 0, sm_split = 0, sm_merge = 0, sm_try_split = 0, sm_try_merge = 0;
    int sm_split_up = 0, sm_merge_up = 0;

    const double* zrow(int j) const { return Z.data() + static_cast<size_t>(j) * d; }

    // parent prior (h0 = mu0 / s0, p0 = 1 / s0) of group g at level h
    double parent_prior(int h, int g, double* h0) const {
        const Level& lv = lev[h];
        int par = lv.parent[g];
        if (h == L - 1 || par < 0) {
            std::fill(h0, h0 + d, 0.0);
            return 1.0;
        }
        double ag = lv.a[g], s0 = 1.0 - ag * ag;
        const double* y = lev[h + 1].Y.data() + static_cast<size_t>(par) * d;
        for (int k = 0; k < d; ++k) h0[k] = (ag / s0) * y[k];
        return 1.0 / s0;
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
                    double a = lam[j], den = 1.0 - a * a;
                    lv.Pc[g] += a * a / den;
                    double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                    const double* x = zrow(j);
                    for (int k = 0; k < d; ++k) H[k] += (a / den) * x[k];
                    lv.size[g]++;
                }
            } else {
                const Level& pv = lev[h - 1];
                for (int c = 0; c < pv.cap(); ++c) {
                    if (!pv.alive[c] || pv.parent[c] < 0) continue;
                    int g = pv.parent[c];
                    double e = 1.0 / pv.Pc[c];
                    double a = pv.a[c], den = 1.0 - a * a + e;
                    lv.Pc[g] += a * a / den;
                    double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                    const double* x = pv.Hc.data() + static_cast<size_t>(c) * d;
                    for (int k = 0; k < d; ++k) H[k] += (a / den) * x[k] / pv.Pc[c];
                    lv.size[g]++;
                }
            }
        }
    }

    void draw_latents() {
        std::vector<double> h0(d);
        for (int h = L - 1; h >= 0; --h) {
            Level& lv = lev[h];
            for (int g = 0; g < lv.cap(); ++g) {
                if (!lv.alive[g]) continue;
                double p0 = parent_prior(h, g, h0.data());
                double P = lv.Pc[g] + p0, sd = 1.0 / std::sqrt(P);
                const double* H = lv.Hc.data() + static_cast<size_t>(g) * d;
                double* y = lv.Y.data() + static_cast<size_t>(g) * d;
                for (int k = 0; k < d; ++k) y[k] = (H[k] + h0[k]) / P + sd * R::norm_rand();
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

    // items: genes (h = 0) or free nodes of the level below
    std::vector<int> items;
    std::vector<double> X;   // item rows, indexed by item slot
    std::vector<double> ee, xxi;
    int* mem; double* ld;
    int n_slots;
    if (h == 0) {
        n_slots = N;
        items.resize(N);
        std::iota(items.begin(), items.end(), 0);
        mem = g0.data(); ld = lam.data();
        ee.assign(N, 0.0);
        xxi = xx;
    } else {
        Level& pv = lev[h - 1];
        n_slots = pv.cap();
        for (int c = 0; c < n_slots; ++c) if (pv.alive[c] && pv.size[c] >= 2) items.push_back(c);
        if (items.size() < 2) return;
        X.assign(static_cast<size_t>(n_slots) * d, 0.0);
        ee.assign(n_slots, std::numeric_limits<double>::infinity());
        xxi.assign(n_slots, 0.0);
        for (int c : items) {
            double* xr = X.data() + static_cast<size_t>(c) * d;
            const double* H = pv.Hc.data() + static_cast<size_t>(c) * d;
            for (int k = 0; k < d; ++k) xr[k] = H[k] / pv.Pc[c];
            ee[c] = 1.0 / pv.Pc[c];
            xxi[c] = sq(xr, d);
        }
        mem = pv.parent.data(); ld = pv.a.data();
    }
    auto xrow = [&](int c) -> const double* {
        return h == 0 ? zrow(c) : X.data() + static_cast<size_t>(c) * d;
    };
    const int Bf_l = static_cast<int>(items.size());

    // full posterior statistics of the level's groups
    int cap = lv.cap();
    std::vector<double> Hf(lv.Hc), Pf(lv.Pc), HH(cap, 0.0), h0(d);
    for (int g = 0; g < cap; ++g) {
        if (!lv.alive[g]) continue;
        double p0 = parent_prior(h, g, h0.data());
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        for (int k = 0; k < d; ++k) H[k] += h0[k];
        Pf[g] += p0;
        HH[g] = sq(H, d);
    }
    auto ensure_cap = [&]() -> int {
        for (int g = 0; g < lv.cap(); ++g) if (!lv.alive[g]) return g;
        int old = lv.cap();
        lv.grow(std::max(16, old));
        Hf.resize(static_cast<size_t>(lv.cap()) * d, 0.0);
        Pf.resize(lv.cap(), 0.0); HH.resize(lv.cap(), 0.0);
        return old;
    };
    auto alloc = [&]() -> int {
        int g = ensure_cap();
        lv.alive[g] = 1; lv.size[g] = 0; lv.parent[g] = -1; lv.a[g] = 0.0;
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        std::fill(H, H + d, 0.0);
        Pf[g] = 1.0; HH[g] = 0.0;
        return g;
    };
    auto add_to = [&](int g, int c, double a) {
        double den = 1.0 - a * a + ee[c];
        double* H = Hf.data() + static_cast<size_t>(g) * d;
        const double* x = xrow(c);
        for (int k = 0; k < d; ++k) H[k] += (a / den) * x[k];
        Pf[g] += a * a / den;
        HH[g] = sq(H, d);
        lv.size[g]++;
        mem[c] = g; ld[c] = a;
    };

    // random order
    std::vector<int> ord(items);
    for (int i = static_cast<int>(ord.size()) - 1; i > 0; --i) std::swap(ord[i], ord[rand_index(i + 1)]);

    std::vector<double> lp, grid_lp(G);
    std::vector<int> kind, tgt;   // kind: 0 root, 1 join, 2 new_root, 3 pair
    std::vector<int> gl, roots_o;
    std::vector<double> xo_buf;
    const ProductGrid& pg = pg_free;
    const int Gm = static_cast<int>(pg.mu.size());
    std::vector<double> pair_ll;   // roots_o x Gm (for sampling the chosen pair)

    for (int c : ord) {
        const double* x = xrow(c);
        const double e = ee[c], xc = xxi[c];
        int cur = mem[c];
        if (cur >= 0) {
            if (lv.size[cur] == 2 && lv.parent[cur] >= 0) { skipped++; continue; }
            if (h >= 1 && lv.size[cur] == 2) {
                for (int o : items) if (o != c && mem[o] == cur) { mem[o] = -1; ld[o] = 0.0; }
                lv.alive[cur] = 0; lv.size[cur] = 0;
            } else {
                double a = ld[c], den = 1.0 - a * a + e;
                double* H = Hf.data() + static_cast<size_t>(cur) * d;
                for (int k = 0; k < d; ++k) H[k] -= (a / den) * x[k];
                Pf[cur] -= a * a / den;
                HH[cur] = sq(H, d);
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
        const double ev_root = -0.5 * d * std::log(1.0 + e) - xc / (2.0 * (1.0 + e));
        lp.clear(); kind.clear(); tgt.clear();
        if (h >= 1) {
            lp.push_back(-(t_part(n_h, B_h, slg_h) + Rr(Bf_h, Rf_h) + Rl(Ro_l + 1)) + ev_root);
            kind.push_back(0); tgt.push_back(-1);
        }
        for (int g : gl) {
            const double* H = Hf.data() + static_cast<size_t>(g) * d;
            double P = Pf[g];
            double xm = dot(H, x, d) / P, mm = HH[g] / (P * P), v = 1.0 / P;
            for (int t = 0; t < G; ++t) grid_lp[t] = ev_one(xc, xm, mm, v, e, ag[t], d) + lw;
            double ev = lse(grid_lp);
            int s = lv.size[g];
            double rr = has_up ? (s == 1 ? t_root(Bf_h + 1, Rf_h + 1) : t_root(Bf_h, Rf_h)) : 0.0;
            lp.push_back(-(t_part(n_h + 1, B_h, slg_h + std::log(s + 1.0)) + rr + Rl(Ro_l)) + ev);
            kind.push_back(1); tgt.push_back(g);
        }
        if (h == 0) {
            lp.push_back(-(t_part(n_h + 1, B_h + 1, slg_h) + Rr(Bf_h, Rf_h)) + ev_root);
            kind.push_back(2); tgt.push_back(-1);
        } else if (Ro_l > 0) {
            pair_ll.assign(static_cast<size_t>(Ro_l) * Gm, 0.0);
            double pri = -(t_part(n_h + 2, B_h + 1, slg_h + std::lgamma(3.0)) + Rr(Bf_h + 1, Rf_h + 1) + Rl(Ro_l - 1));
            for (int r = 0; r < Ro_l; ++r) {
                int o = roots_o[r];
                const double* xo = xrow(o);
                double xy = dot(xo, x, d), s1 = 1.0 + e, s2 = 1.0 + ee[o], yy = xxi[o];
                double* row = pair_ll.data() + static_cast<size_t>(r) * Gm;
                for (int t = 0; t < Gm; ++t) {
                    double mu = pg.mu[t], det = s1 * s2 - mu * mu;
                    row[t] = -0.5 * d * std::log(det) - (s2 * xc - 2.0 * mu * xy + s1 * yy) / (2.0 * det) + pg.logw[t];
                }
                double ev_o = -0.5 * d * std::log(1.0 + ee[o]) - yy / (2.0 * (1.0 + ee[o]));
                lp.push_back(pri + lse(row, Gm) - ev_o);
                kind.push_back(3); tgt.push_back(r);
            }
        }
        int pick = draw_log(lp);
        int k = kind[pick];
        if (k == 0) { mem[c] = -1; ld[c] = 0.0; continue; }
        if (k == 1) {
            int g = tgt[pick];
            const double* H = Hf.data() + static_cast<size_t>(g) * d;
            double P = Pf[g];
            double xm = dot(H, x, d) / P, mm = HH[g] / (P * P), v = 1.0 / P;
            for (int t = 0; t < G; ++t) grid_lp[t] = ev_one(xc, xm, mm, v, e, ag[t], d);
            add_to(g, c, ag[draw_log(grid_lp)]);
        } else if (k == 2) {
            int g = alloc();
            add_to(g, c, ag[rand_index(G)]);
        } else {
            int r = tgt[pick], o = roots_o[r];
            int im = draw_log(pair_ll.data() + static_cast<size_t>(r) * Gm, Gm);
            const auto& prs = pg.pairs[im];
            auto pr = prs[rand_index(static_cast<int>(prs.size()))];
            int g = alloc();
            add_to(g, c, ag[pr.first]);
            add_to(g, o, a_free[pr.second]);
        }
    }
}

// Items of a level as seen by the merge-split move: genes at level 0,
// free nodes of the level below (with their subtree observation) above.
struct Items {
    std::vector<int> ids;
    std::vector<const double*> x;   // by slot
    std::vector<double> xx, ee, buf;
    int* mem = nullptr; double* ld = nullptr;
};

Items make_items(State& st, int h) {
    Items it;
    const int d = st.d;
    if (h == 0) {
        it.ids.resize(st.N);
        std::iota(it.ids.begin(), it.ids.end(), 0);
        it.x.resize(st.N);
        for (int j = 0; j < st.N; ++j) it.x[j] = st.zrow(j);
        it.xx = st.xx; it.ee.assign(st.N, 0.0);
        it.mem = st.g0.data(); it.ld = st.lam.data();
    } else {
        Level& pv = st.lev[h - 1];
        const int ns = pv.cap();
        it.buf.assign(static_cast<size_t>(ns) * d, 0.0);
        it.x.assign(ns, nullptr); it.xx.assign(ns, 0.0); it.ee.assign(ns, 0.0);
        for (int c = 0; c < ns; ++c) {
            if (!pv.alive[c] || pv.size[c] < 2) continue;
            it.ids.push_back(c);
            double* xr = it.buf.data() + static_cast<size_t>(c) * d;
            const double* H = pv.Hc.data() + static_cast<size_t>(c) * d;
            for (int k = 0; k < d; ++k) xr[k] = H[k] / pv.Pc[c];
            it.x[c] = xr; it.ee[c] = 1.0 / pv.Pc[c]; it.xx[c] = sq(xr, d);
        }
        it.mem = pv.parent.data(); it.ld = pv.a.data();
    }
    return it;
}

// Log marginal of a group's items (loadings `a`) with its latent integrated
// out, given the parent prior (h0, p0).
double group_logM(const Items& it, int d, const std::vector<int>& idx, const std::vector<double>& a,
                  const double* h0, double p0) {
    std::vector<double> H(h0, h0 + d);
    double P = p0, s = 0.0;
    for (size_t t = 0; t < idx.size(); ++t) {
        int c = idx[t];
        double s2 = 1.0 - a[t] * a[t] + it.ee[c];
        const double* x = it.x[c];
        s += -0.5 * d * std::log(s2) - it.xx[c] / (2.0 * s2);
        P += a[t] * a[t] / s2;
        for (int k = 0; k < d; ++k) H[k] += (a[t] / s2) * x[k];
    }
    double hh0 = 0.0;
    for (int k = 0; k < d; ++k) hh0 += h0[k] * h0[k];
    return s + 0.5 * d * std::log(p0) - hh0 / (2.0 * p0) - 0.5 * d * std::log(P) + sq(H.data(), d) / (2.0 * P);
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
// -> side 1 when two sides). With fixed_* given, computes the probability
// of reproducing them instead of drawing.
struct SeqAlloc { std::vector<int> side; std::vector<double> a; double lq = 0.0; };

SeqAlloc seq_alloc(const Items& it, int d, const std::vector<double>& ag,
                   const std::vector<int>& ord, int n_anchor, bool two,
                   const std::vector<const double*>& h0s, const std::vector<double>& p0s,
                   const std::vector<int>* fixed_side, const std::vector<double>* fixed_a) {
    const int G = static_cast<int>(ag.size());
    const double lw = -std::log(static_cast<double>(G));
    const int ns = two ? 2 : 1;
    std::vector<std::vector<double>> H(ns);
    std::vector<double> P(ns), HHs(ns);
    std::vector<int> n(ns, 0);
    for (int s = 0; s < ns; ++s) {
        H[s].assign(h0s[s], h0s[s] + d);
        P[s] = p0s[s];
        HHs[s] = sq(H[s].data(), d);
    }
    SeqAlloc out;
    std::vector<double> w(static_cast<size_t>(ns) * G);
    for (size_t t = 0; t < ord.size(); ++t) {
        int k = ord[t];
        const double* x = it.x[k];
        double xc = it.xx[k], e = it.ee[k];
        for (int s = 0; s < ns; ++s) {
            double xm = dot(H[s].data(), x, d) / P[s], mm = HHs[s] / (P[s] * P[s]), v = 1.0 / P[s];
            for (int g = 0; g < G; ++g) w[static_cast<size_t>(s) * G + g] = ev_one(xc, xm, mm, v, e, ag[g], d) + lw;
        }
        int s_sel, ia;
        if (static_cast<int>(t) < n_anchor) {
            s_sel = two ? static_cast<int>(t) : 0;
            double* row = w.data() + static_cast<size_t>(s_sel) * G;
            double z = lse(row, G);
            if (fixed_a) {
                ia = static_cast<int>(std::find(ag.begin(), ag.end(), (*fixed_a)[t]) - ag.begin());
            } else ia = draw_log(row, G);
            out.lq += row[ia] - z;
        } else {
            if (two) for (int s = 0; s < ns; ++s) for (int g = 0; g < G; ++g) w[static_cast<size_t>(s) * G + g] += std::log(std::max(n[s], 1));
            double z = lse(w);
            if (fixed_a) {
                s_sel = fixed_side ? (*fixed_side)[t] : 0;
                ia = static_cast<int>(std::find(ag.begin(), ag.end(), (*fixed_a)[t]) - ag.begin());
            } else {
                int o = draw_log(w);
                s_sel = o / G; ia = o % G;
            }
            out.lq += w[static_cast<size_t>(s_sel) * G + ia] - z;
        }
        double a = ag[ia], s2 = 1.0 - a * a + e;
        for (int q = 0; q < d; ++q) H[s_sel][q] += (a / s2) * x[q];
        P[s_sel] += a * a / s2;
        HHs[s_sel] = sq(H[s_sel].data(), d);
        n[s_sel]++;
        out.side.push_back(s_sel); out.a.push_back(a);
    }
    return out;
}

// Sequentially allocated merge-split (Dahl 2003) at level h, loadings
// proposed with the allocation. Pick an item i (root items are left
// alone); with probability 1/2 propose to split its group (j drawn from the
// group), otherwise to merge it with another group (drawn uniformly, j
// drawn inside it). The group holding i keeps the original parent; the
// group holding j is a root, and a merge needs it to be one. Above the
// genes both parts of a split need two children. The pair-selection
// probabilities enter the ratio.
void State::split_merge(int h, int n_prop) {
    Level& lv = lev[h];
    const bool has_up = h < L - 1;
    const std::vector<double>& ag = (h == 0) ? a_gene : a_free;
    const int min_size = (h == 0) ? 1 : 2;
    Items it = make_items(*this, h);
    const int n_items = static_cast<int>(it.ids.size());
    if (n_items < 2) return;
    int* mem = it.mem; double* ld = it.ld;
    std::vector<double> h0g(d), zero(d, 0.0);
    std::vector<int> gl, sizes; std::vector<char> root;
    int& n_split = (h == 0) ? sm_split : sm_split_up;
    int& n_merge = (h == 0) ? sm_merge : sm_merge_up;
    for (int iter = 0; iter < n_prop; ++iter) {
        int i = it.ids[rand_index(n_items)];
        int gi = mem[i];
        if (gi < 0) continue;
        gl.clear(); sizes.clear(); root.clear();
        for (int g = 0; g < lv.cap(); ++g) if (lv.alive[g]) { gl.push_back(g); sizes.push_back(lv.size[g]); root.push_back(lv.parent[g] < 0); }
        const double base_prior = level_prior(sizes, root, has_up);
        double p0g = parent_prior(h, gi, h0g.data());
        const int ki = static_cast<int>(std::find(gl.begin(), gl.end(), gi) - gl.begin());
        if (R::unif_rand() < 0.5) {
            std::vector<int> memb;
            for (int c : it.ids) if (mem[c] == gi) memb.push_back(c);
            const int n_g = static_cast<int>(memb.size());
            if (n_g < 2 * min_size) continue;
            if (h == 0) sm_try_split++;
            int j;
            { std::vector<int> oth; for (int m : memb) if (m != i) oth.push_back(m); j = oth[rand_index(n_g - 1)]; }
            std::vector<int> ord = {i, j};
            for (int m : memb) if (m != i && m != j) ord.push_back(m);
            for (int t = static_cast<int>(ord.size()) - 1; t > 2; --t) std::swap(ord[t], ord[2 + rand_index(t - 1)]);
            SeqAlloc sa = seq_alloc(it, d, ag, ord, 2, true, {h0g.data(), zero.data()}, {p0g, 1.0}, nullptr, nullptr);
            std::vector<int> S1, S2; std::vector<double> a1, a2, a_old;
            for (size_t t = 0; t < ord.size(); ++t) {
                (sa.side[t] == 0 ? S1 : S2).push_back(ord[t]);
                (sa.side[t] == 0 ? a1 : a2).push_back(sa.a[t]);
                a_old.push_back(ld[ord[t]]);
            }
            if (static_cast<int>(S1.size()) < min_size || static_cast<int>(S2.size()) < min_size) continue;
            if (S1.size() == 1 && lv.parent[gi] >= 0) continue;
            SeqAlloc ma = seq_alloc(it, d, ag, ord, 2, false, {h0g.data()}, {p0g}, nullptr, &a_old);
            double lM_old = group_logM(it, d, ord, a_old, h0g.data(), p0g);
            double lM_new = group_logM(it, d, S1, a1, h0g.data(), p0g) + group_logM(it, d, S2, a2, zero.data(), 1.0);
            std::vector<int> sz_new; std::vector<char> rt_new;
            for (size_t q = 0; q < gl.size(); ++q) if (static_cast<int>(q) != ki) { sz_new.push_back(sizes[q]); rt_new.push_back(root[q]); }
            sz_new.push_back(static_cast<int>(S1.size())); rt_new.push_back(root[ki]);
            sz_new.push_back(static_cast<int>(S2.size())); rt_new.push_back(1);
            double lp_new = -level_prior(sz_new, rt_new, has_up);
            int B_new = static_cast<int>(gl.size()) + 1;
            double lsel_f = -std::log(n_g - 1.0), lsel_r = -std::log(B_new - 1.0) - std::log(static_cast<double>(S2.size()));
            double logA = (lM_new + lp_new) - (lM_old - base_prior) + (ma.lq + lsel_r) - (sa.lq + lsel_f);
            if (std::log(R::unif_rand()) < logA) {
                n_split++;
                int gj = -1;
                for (int g = 0; g < lv.cap(); ++g) if (!lv.alive[g]) { gj = g; break; }
                if (gj < 0) { gj = lv.cap(); lv.grow(std::max(16, lv.cap())); }
                lv.alive[gj] = 1; lv.parent[gj] = -1; lv.a[gj] = 0.0;
                lv.size[gi] = static_cast<int>(S1.size()); lv.size[gj] = static_cast<int>(S2.size());
                for (int m : S2) mem[m] = gj;
                for (size_t t = 0; t < ord.size(); ++t) ld[ord[t]] = sa.a[t];
            }
        } else {
            std::vector<int> others;
            for (int g : gl) if (g != gi) others.push_back(g);
            if (others.empty()) continue;
            int gj = others[rand_index(static_cast<int>(others.size()))];
            if (lv.parent[gj] >= 0) continue;
            if (h == 0) sm_try_merge++;
            std::vector<int> M1, M2;
            for (int c : it.ids) { if (mem[c] == gi) M1.push_back(c); else if (mem[c] == gj) M2.push_back(c); }
            int j = M2[rand_index(static_cast<int>(M2.size()))];
            std::vector<int> ord = {i, j};
            for (int m : M1) if (m != i) ord.push_back(m);
            for (int m : M2) if (m != j) ord.push_back(m);
            for (int t = static_cast<int>(ord.size()) - 1; t > 2; --t) std::swap(ord[t], ord[2 + rand_index(t - 1)]);
            SeqAlloc ma = seq_alloc(it, d, ag, ord, 2, false, {h0g.data()}, {p0g}, nullptr, nullptr);
            std::vector<int> side_now; std::vector<double> a_now;
            for (int m : ord) { side_now.push_back(mem[m] == gi ? 0 : 1); a_now.push_back(ld[m]); }
            SeqAlloc sa = seq_alloc(it, d, ag, ord, 2, true, {h0g.data(), zero.data()}, {p0g, 1.0}, &side_now, &a_now);
            std::vector<double> a1, a2;
            for (int m : M1) a1.push_back(ld[m]);
            for (int m : M2) a2.push_back(ld[m]);
            double lM_old = group_logM(it, d, M1, a1, h0g.data(), p0g) + group_logM(it, d, M2, a2, zero.data(), 1.0);
            double lM_new = group_logM(it, d, ord, ma.a, h0g.data(), p0g);
            const int kj = static_cast<int>(std::find(gl.begin(), gl.end(), gj) - gl.begin());
            std::vector<int> sz_new; std::vector<char> rt_new;
            for (size_t q = 0; q < gl.size(); ++q) if (static_cast<int>(q) != ki && static_cast<int>(q) != kj) { sz_new.push_back(sizes[q]); rt_new.push_back(root[q]); }
            const int n_merged = static_cast<int>(M1.size() + M2.size());
            sz_new.push_back(n_merged); rt_new.push_back(root[ki]);
            double lp_new = -level_prior(sz_new, rt_new, has_up);
            double lsel_f = -std::log(gl.size() - 1.0) - std::log(static_cast<double>(M2.size()));
            double lsel_r = -std::log(n_merged - 1.0);
            double logA = (lM_new + lp_new) - (lM_old - base_prior) + (sa.lq + lsel_r) - (ma.lq + lsel_f);
            if (std::log(R::unif_rand()) < logA) {
                n_merge++;
                for (int m : M2) mem[m] = gi;
                for (size_t t = 0; t < ord.size(); ++t) ld[ord[t]] = ma.a[t];
                lv.size[gi] = n_merged; lv.size[gj] = 0; lv.alive[gj] = 0; lv.parent[gj] = -1;
            }
        }
    }
}

std::vector<double> make_grid(int G, bool positive) {
    std::vector<double> g(G);
    for (int i = 0; i < G; ++i) g[i] = positive ? (i + 0.5) / G : -1.0 + (2.0 * i + 1.0) / G;
    return g;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List cpp_block_factor_sample(Rcpp::NumericMatrix Z, Rcpp::IntegerVector init, int levels,
                                   int grid, bool positive, int sweeps, int burnin, int thin,
                                   int merge_split, int merge_split_upper, bool verbose) {
    State st;
    st.N = Z.nrow(); st.d = Z.ncol(); st.L = levels;
    const int N = st.N, d = st.d, L = st.L;
    st.Z.resize(static_cast<size_t>(N) * d);
    st.xx.assign(N, 0.0);
    for (int j = 0; j < N; ++j) for (int k = 0; k < d; ++k) {
        st.Z[static_cast<size_t>(j) * d + k] = Z(j, k);
        st.xx[j] += Z(j, k) * Z(j, k);
    }
    st.a_gene = make_grid(grid, positive);
    st.a_free = make_grid(grid, false);
    st.pg_free = make_product_grid(st.a_free, st.a_free);
    st.lev.resize(L);
    int B0 = 0;
    st.g0.resize(N);
    for (int j = 0; j < N; ++j) { st.g0[j] = init[j] - 1; B0 = std::max(B0, init[j]); }
    for (int h = 0; h < L; ++h) { st.lev[h].d = d; st.lev[h].grow(h == 0 ? B0 + 32 : 32); }
    for (int j = 0; j < N; ++j) st.lev[0].alive[st.g0[j]] = 1;
    // loadings from the correlation with the group mean, snapped to the grid
    st.lam.assign(N, 0.0);
    {
        std::vector<double> m(static_cast<size_t>(B0) * d, 0.0);
        std::vector<int> n(B0, 0);
        for (int j = 0; j < N; ++j) { n[st.g0[j]]++; for (int k = 0; k < d; ++k) m[static_cast<size_t>(st.g0[j]) * d + k] += st.zrow(j)[k]; }
        for (int j = 0; j < N; ++j) {
            int g = st.g0[j];
            double r = 0.0;
            if (n[g] > 1) {
                const double* mg = m.data() + static_cast<size_t>(g) * d;
                double mm = sq(mg, d);
                if (mm > 0) r = dot(st.zrow(j), mg, d) / std::sqrt(d * mm);
            }
            int best = 0;
            for (int t = 1; t < grid; ++t) if (std::fabs(st.a_gene[t] - r) < std::fabs(st.a_gene[best] - r)) best = t;
            st.lam[j] = st.a_gene[best];
        }
    }
    const int total = burnin + sweeps;
    const int n_keep = thin > 0 ? sweeps / thin : 0;
    Rcpp::IntegerMatrix trace(total, 2 * L + 10);
    Rcpp::List samples(n_keep);
    int kept = 0;
    for (int s = 0; s < total; ++s) {
        Rcpp::checkUserInterrupt();
        st.skipped = st.sm_split = st.sm_merge = st.sm_try_split = st.sm_try_merge = 0;
        st.sm_split_up = st.sm_merge_up = 0;
        st.recompute();
        st.draw_latents();
        for (int h = 0; h < L; ++h) {
            st.recompute();
            st.move_level(h);
            if (h == 0 && merge_split > 0) st.split_merge(0, merge_split);
            if (h > 0 && merge_split_upper > 0) st.split_merge(h, merge_split_upper);
        }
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
            samples[kept++] = Rcpp::List::create(Rcpp::Named("id") = anc, Rcpp::Named("level") = lvl);
        }
    }
    Rcpp::CharacterVector cn(2 * L + 10);
    cn[0] = "sweep";
    for (int h = 0; h < L; ++h) { cn[1 + h] = "B" + std::to_string(h + 1); cn[1 + L + h] = "R" + std::to_string(h + 1); }
    cn[1 + 2 * L] = "groups2"; cn[2 + 2 * L] = "genes_grouped"; cn[3 + 2 * L] = "largest";
    cn[4 + 2 * L] = "skipped"; cn[5 + 2 * L] = "split"; cn[6 + 2 * L] = "merge"; cn[7 + 2 * L] = "tried_sm";
    cn[8 + 2 * L] = "split_upper"; cn[9 + 2 * L] = "merge_upper";
    Rcpp::colnames(trace) = cn;
    // final state
    Rcpp::List levs(L);
    for (int h = 0; h < L; ++h) {
        const Level& lv = st.lev[h];
        Rcpp::LogicalVector alive(lv.cap());
        Rcpp::IntegerVector parent(lv.cap());
        Rcpp::NumericVector a(lv.cap());
        for (int g = 0; g < lv.cap(); ++g) { alive[g] = lv.alive[g]; parent[g] = lv.parent[g] < 0 ? NA_INTEGER : lv.parent[g] + 1; a[g] = lv.a[g]; }
        levs[h] = Rcpp::List::create(Rcpp::Named("alive") = alive, Rcpp::Named("parent") = parent, Rcpp::Named("a") = a);
    }
    Rcpp::IntegerVector g0(N); Rcpp::NumericVector lam(N);
    for (int j = 0; j < N; ++j) { g0[j] = st.g0[j] + 1; lam[j] = st.lam[j]; }
    return Rcpp::List::create(Rcpp::Named("samples") = samples, Rcpp::Named("trace") = trace,
                              Rcpp::Named("blocks") = g0, Rcpp::Named("loadings") = lam,
                              Rcpp::Named("levels") = levs);
}
