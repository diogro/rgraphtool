// rgraphtool: R/C++ port of graph-tool
//
// Copyright (C) 2006-2025 Tiago de Paula Peixoto <tiago@skewed.de> (graph-tool)
// Copyright (C) 2026 Diogo Melo
//
// This program is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License as published by the Free
// Software Foundation; either version 3 of the License, or (at your option) any
// later version.
//
// Moves of one level of a nested state (ranked, layered and weighted models),
// after graph-tool 4.2: single-node moves, and the merge, split and
// merge-split moves of loops/merge_split.hh as the nested states run them
// (only groups with the same parent merge; the two halves of a split keep
// the parent).
//
// Every move is judged by the change of the whole nested description length.
// It is the sum of two parts:
//  - the change of level l itself, which the level returns for each node
//    moved (proportional to the degree of the node);
//  - the change of the levels above, whose edges are the edge counts
//    between the groups of level l. Those levels are rebuilt from the groups
//    of level l; the levels below l, and level l itself, are not touched.
// The levels that were replaced are kept until the move is decided, and put
// back if it is rejected.
//
// The hierarchy H provides
//   int num_levels()
//   std::vector<int> blocks_above(int l)   groups of the nodes of level l + 1,
//                                          as 0, ..., B - 1 in label order
//                                          (empty for the top level)
//   double rest_entropy(int l)             description length of the levels
//                                          above l, plus the terms shared by
//                                          all levels
//   void rebuild_above(int l, const std::vector<int>* part)
//                                          rebuild the levels above l; `part`
//                                          is the partition of level l + 1
//                                          when the groups of level l changed
//   void restore_above(int l)              undo the last rebuild_above()
//   void discard_stash()                   forget the replaced levels
// rebuild_above() and restore_above() must leave level l where it is in
// memory.
//
// A level Lv provides N(), B(), group(v), size(r), members(r), occupied(),
// empty_group(), random_occupied(rng), move(v, s), virtual_move(v, s),
// apply_last_virtual_move(v, s), sample_group(v, c, rng), move_prob(v, s, c).
// Node i of level l + 1 is the i-th occupied group of level l in label
// order.
//
// The label policy Lab gives a new group what the partition does not hold
// (the rank of a group of the ranked model); NoLabels is for levels whose
// groups carry nothing.

#ifndef RGT_NESTED_MOVES_H
#define RGT_NESTED_MOVES_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace rgt_nested {

struct Opts {
    double beta = 1.0;
    double d = 0.01;
    bool multiflip = true;
    size_t B_min = 1;
    size_t B_max = std::numeric_limits<size_t>::max();
    int gibbs_sweeps = 10;  // Gibbs sweeps of a split, the last one the proposal
};

struct Stats {
    double dS = 0.0;
    size_t nattempts = 0, nmoves = 0;
    // accepted merge, split and merge-split moves
    size_t split = 0, merge = 0, mergesplit = 0;
};

// Groups of the nodes of a level as 0, ..., B - 1 in label order
template <class Lv>
std::vector<int> contiguous_blocks(const Lv& lv) {
    std::vector<int> occ(lv.occupied().begin(), lv.occupied().end());
    std::sort(occ.begin(), occ.end());
    std::vector<int> pos(occ.empty() ? 0 : occ.back() + 1, -1);
    for (size_t i = 0; i < occ.size(); ++i) pos[occ[i]] = static_cast<int>(i);
    std::vector<int> out(lv.N());
    for (int v = 0; v < lv.N(); ++v) out[v] = pos[lv.group(v)];
    return out;
}

struct NoLabels {
    // do the two groups hold the same label (so that swapping their members
    // gives the same state)?
    template <class Lv> bool same(const Lv&, int, int) const { return true; }
    template <class Lv> long label(const Lv&, int) const { return 0; }
    // log probability of the label drawn for a new group among B groups
    double log_open_prob(size_t) const { return 0.0; }
    // draws the label of the empty group t; returns the description length change
    template <class Lv, class Rng> double open(Lv&, int, size_t, Rng&) const { return 0.0; }
    // the group with label k emptied
    template <class Lv> double close(Lv&, long) const { return 0.0; }
    // gives the empty group g the label k
    template <class Lv> double reopen(Lv&, int, long) const { return 0.0; }
};

template <class H, class Lv, class Lab, class Rng>
class LevelSampler {
public:
    LevelSampler(H& h, int l, Lv& lv, Lab& lab, Rng& rng, const Opts& o, Stats& st)
        : _h(h), _l(l), _lv(lv), _lab(lab), _rng(rng), _o(o), _st(st),
          _top(l + 1 >= h.num_levels()), _S_rest(h.rest_entropy(l)) {}

    // One visit of every node: with probability d a move that changes the
    // number of groups, otherwise a move between existing groups.
    //  - split-off: v, in a group of two or more nodes with parent P, moves
    //    to a new group under P;
    //  - absorb: v, alone in its group with parent P, joins one of the K
    //    other groups with parent P, chosen uniformly.
    // A move between existing groups never empties one, so its reverse is a
    // move of the same kind. The groups of the top level share one parent.
    void node_moves(double c) {
        int N = _lv.N();
        if (N <= 1) return;
        std::vector<int> vs(N);
        std::iota(vs.begin(), vs.end(), 0);
        _rng.shuffle(vs);
        const double d = (_o.d > 0.0) ? std::min(_o.d, 1.0) : 0.0;
        for (int v : vs) {
            if (d > 0.0 && _rng.unif() < d) {
                bchange(v);
                continue;
            }
            if (_lv.B() <= 1) continue;
            int r = _lv.group(v);
            if (_lv.size(r) <= 1) continue;
            int t = _lv.sample_group(v, c, _rng);
            if (t == r || _lv.size(t) == 0) continue;
            ++_st.nattempts;
            double pfwd = _lv.move_prob(v, t, c);
            if (pfwd <= 0.0) continue;
            double dS_l = _lv.move(v, t);
            double prev = _lv.move_prob(v, r, c);
            double dS = eval(dS_l, nullptr);
            bool ok = std::isinf(_o.beta)
                ? (dS < 0.0)
                : (prev > 0.0 && accept(dS, std::log(prev) - std::log(pfwd)));
            if (ok) {
                keep(dS);
            } else {
                _lv.move(v, r);
                _h.restore_above(_l);
            }
        }
    }

    // Merge, split and merge-split attempts. Their number is the same in
    // every state, and so are the probabilities of the three kinds; an
    // attempt that cannot be made counts as rejected.
    void multiflip_moves() {
        int N = _lv.N();
        if (N <= 1) return;
        // three attempts, as graph-tool makes on average in one sweep with
        // its default weights: each moves a whole group several times, so
        // many more would cost far more than the node moves
        const size_t n_ms = 3;
        for (size_t i = 0; i < n_ms; ++i) {
            ++_st.nattempts;
            size_t kind = _rng.index(3);
            if (kind == 0) split_move();
            else if (kind == 1) merge_move();
            else mergesplit_move();
        }
    }

private:
    H& _h;
    int _l;
    Lv& _lv;
    Lab& _lab;
    Rng& _rng;
    const Opts& _o;
    Stats& _st;
    bool _top;
    double _S_rest;       // rest_entropy(l) of the current state
    double _S_rest_new = 0.0;
    double _acc = 0.0;    // change of level l since the move started

    static constexpr double INF = std::numeric_limits<double>::infinity();

    static double lse(double a, double b) {
        if (a == -INF) return b;
        if (b == -INF) return a;
        double m = std::max(a, b);
        return m + std::log(std::exp(a - m) + std::exp(b - m));
    }

    bool accept(double dS, double log_q_ratio) {
        if (std::isnan(dS) || std::isnan(log_q_ratio)) return false;
        if (std::isinf(_o.beta)) return dS < 0.0;
        double log_a = -_o.beta * dS + log_q_ratio;
        return log_a >= 0.0 || std::log(_rng.unif()) < log_a;
    }

    // Parent of every occupied group, by group label
    std::vector<int> parents() const {
        std::vector<int> occ(_lv.occupied().begin(), _lv.occupied().end());
        std::sort(occ.begin(), occ.end());
        std::vector<int> par(occ.empty() ? 0 : occ.back() + 1, -1);
        if (_top) {
            for (int g : occ) par[g] = 0;
        } else {
            std::vector<int> up = _h.blocks_above(_l);
            for (size_t i = 0; i < occ.size(); ++i) par[occ[i]] = up[i];
        }
        return par;
    }

    // Partition of level l + 1 for the groups level l has now
    std::vector<int> up_part(const std::vector<int>& par) const {
        std::vector<int> occ(_lv.occupied().begin(), _lv.occupied().end());
        std::sort(occ.begin(), occ.end());
        std::vector<int> out(occ.size());
        for (size_t i = 0; i < occ.size(); ++i) out[i] = par[occ[i]];
        return out;
    }

    // Change of the whole description length, after level l changed by dS_l
    double eval(double dS_l, const std::vector<int>* part) {
        _h.rebuild_above(_l, part);
        _S_rest_new = _h.rest_entropy(_l);
        return dS_l + _S_rest_new - _S_rest;
    }

    void keep(double dS) {
        _S_rest = _S_rest_new;
        _h.discard_stash();
        _st.dS += dS;
        ++_st.nmoves;
    }

    void bchange(int v) {
        int r = _lv.group(v);
        size_t B = static_cast<size_t>(_lv.B());
        std::vector<int> par = parents();
        int P = par[r];
        if (_lv.size(r) >= 2) {
            if (_l == 0 && B >= _o.B_max) return;
            int t = _lv.empty_group();
            if (t < 0) return;
            int K = 0;  // groups with parent P before the move (r is one)
            for (int g : _lv.occupied()) if (par[g] == P) ++K;
            ++_st.nattempts;
            double dS_l = _lab.open(_lv, t, B, _rng);
            long k = _lab.label(_lv, t);
            dS_l += _lv.move(v, t);
            if (static_cast<size_t>(t) >= par.size()) par.resize(t + 1, -1);
            par[t] = P;
            std::vector<int> part = up_part(par);
            double dS = eval(dS_l, _top ? nullptr : &part);
            double log_q = -std::log(static_cast<double>(K)) - _lab.log_open_prob(B);
            if (accept(dS, log_q)) {
                keep(dS);
            } else {
                _lv.move(v, r);
                _lab.close(_lv, k);
                _h.restore_above(_l);
            }
        } else {
            if (_l == 0 && B <= _o.B_min) return;
            std::vector<int> cand;
            for (int g : _lv.occupied()) if (g != r && par[g] == P) cand.push_back(g);
            if (cand.empty()) return;
            // the order of the occupied groups is not part of the state
            std::sort(cand.begin(), cand.end());
            int tgt = cand[_rng.index(cand.size())];
            ++_st.nattempts;
            long k = _lab.label(_lv, r);
            double dS_l = _lv.move(v, tgt);
            dS_l += _lab.close(_lv, k);
            std::vector<int> part = up_part(par);
            double dS = eval(dS_l, _top ? nullptr : &part);
            // reverse: v splits off into a new group with the label r had
            double log_q = std::log(static_cast<double>(cand.size())) + _lab.log_open_prob(B - 1);
            if (accept(dS, log_q)) {
                keep(dS);
            } else {
                _lab.reopen(_lv, r, k);
                _lv.move(v, r);
                _h.restore_above(_l);
            }
        }
    }

    // --- merge and split -------------------------------------------------
    //
    // A split of a set of nodes into two groups is proposed in three steps.
    // The nodes are placed at random (graph-tool's random stage; its
    // scatter and coalesce stages are not ported); `gibbs_sweeps - 1` Gibbs
    // sweeps between the two groups follow, the first half at beta = 1. That gives
    // the launch state, which depends on the set of nodes only, not on how
    // they were divided before. One more Gibbs sweep from the launch state
    // gives the proposal, and its probability is the proposal probability.
    // The reverse probability of a merge is the probability that this last
    // sweep, from a launch state drawn the same way, recreates the two
    // merged groups: the sweep is replayed with every outcome forced.
    //
    // The Gibbs steps use the change of level l alone, which does not
    // depend on the levels above; the acceptance uses the whole change. A
    // node alone in its group stays, so both groups stay occupied.

    // One Gibbs step of v between r and t. With target < 0 the group is
    // sampled, otherwise v is put in group `target`. Returns the log
    // probability of the outcome.
    double gibbs(int v, int r, int t, double beta, int target) {
        int cur = _lv.group(v);
        int oth = (cur == r) ? t : r;
        if (_lv.size(cur) <= 1) return (target == oth) ? -INF : 0.0;
        double dS = _lv.virtual_move(v, oth);
        if (std::isinf(beta)) {
            if (target < 0 ? (dS < 0.0) : (target == oth)) {
                _lv.apply_last_virtual_move(v, oth);
                _acc += dS;
            }
            return 0.0;
        }
        double x = -beta * dS;  // log odds of the other group
        double lp_oth = (x > 0) ? -std::log1p(std::exp(-x)) : x - std::log1p(std::exp(x));
        double lp_cur = (x > 0) ? -x - std::log1p(std::exp(-x)) : -std::log1p(std::exp(x));
        bool go = (target < 0) ? (_rng.unif() < std::exp(lp_oth)) : (target == oth);
        if (go) {
            if (!std::isfinite(dS)) return -INF;
            _lv.apply_last_virtual_move(v, oth);
            _acc += dS;
            return lp_oth;
        }
        return lp_cur;
    }

    // Put the nodes with `in_t` set in t and the others in r
    void set(const std::vector<int>& vs, const std::vector<char>& in_t, int r, int t) {
        for (int v : vs) if (_lv.group(v) != r) _acc += _lv.move(v, r);
        for (size_t i = 0; i < vs.size(); ++i) if (in_t[i]) _acc += _lv.move(vs[i], t);
    }

    void all_to(const std::vector<int>& vs, int r) {
        for (int v : vs) if (_lv.group(v) != r) _acc += _lv.move(v, r);
    }

    // Launch state of a split of vs (all in r, at least two) into r and the
    // empty group t. Shuffles vs, which fixes the order of the sweeps.
    void launch(std::vector<int>& vs, int r, int t, std::vector<char>& out) {
        _rng.shuffle(vs);
        _acc += _lv.move(vs[1], t);
        for (size_t i = 2; i < vs.size(); ++i)
            if (_rng.unif() < 0.5) _acc += _lv.move(vs[i], t);
        for (int sw = 1; sw < _o.gibbs_sweeps; ++sw) {
            double bsw = (!std::isinf(_o.beta) && sw <= (_o.gibbs_sweeps - 1) / 2) ? 1.0 : _o.beta;
            for (int v : vs) gibbs(v, r, t, bsw, -1);
        }
        out.resize(vs.size());
        for (size_t i = 0; i < vs.size(); ++i) out[i] = (_lv.group(vs[i]) == t);
    }

    // The last sweep, sampled: sets `prop` and returns its log probability
    double scan_sample(const std::vector<int>& vs, int r, int t, std::vector<char>& prop) {
        double lp = 0.0;
        prop.resize(vs.size());
        for (size_t i = 0; i < vs.size(); ++i) {
            lp += gibbs(vs[i], r, t, _o.beta, -1);
            prop[i] = (_lv.group(vs[i]) == t);
        }
        return lp;
    }

    // Log probability that the last sweep, from the launch state, gives the
    // division `target` (its swap, with flip). Leaves the state anywhere.
    double scan_prob(const std::vector<int>& vs, const std::vector<char>& from,
                     const std::vector<char>& target, bool flip, int r, int t) {
        set(vs, from, r, t);
        double lp = 0.0;
        for (size_t i = 0; i < vs.size(); ++i) {
            bool to_t = flip ? !target[i] : target[i];
            lp += gibbs(vs[i], r, t, _o.beta, to_t ? t : r);
            if (lp == -INF) break;
        }
        return lp;
    }

    // Two groups drawn uniformly and independently: a pair in a given order
    // has probability 1 / B^2. Returns false if they are the same group or
    // have different parents.
    bool draw_pair(int& a, int& b, const std::vector<int>& par) {
        // drawn from the labels in order: the order of occupied() is not
        // part of the state
        std::vector<int> occ(_lv.occupied().begin(), _lv.occupied().end());
        std::sort(occ.begin(), occ.end());
        a = occ[_rng.index(occ.size())];
        b = occ[_rng.index(occ.size())];
        return a != b && par[a] == par[b];
    }

    // Split r into r and a new group t under the same parent
    void split_move() {
        size_t B = static_cast<size_t>(_lv.B());
        if (_l == 0 && B >= _o.B_max) return;
        std::vector<int> occ(_lv.occupied().begin(), _lv.occupied().end());
        std::sort(occ.begin(), occ.end());
        int r = occ[_rng.index(occ.size())];
        if (_lv.size(r) < 2) return;
        int t = _lv.empty_group();
        if (t < 0) return;
        std::vector<int> par = parents();
        std::vector<int> vs(_lv.members(r).begin(), _lv.members(r).end());
        std::sort(vs.begin(), vs.end());
        _acc = _lab.open(_lv, t, B, _rng);
        long k = _lab.label(_lv, t);
        bool same = _lab.same(_lv, r, t);
        std::vector<char> lstate, prop;
        launch(vs, r, t, lstate);
        double lp = scan_sample(vs, r, t, prop);
        double dS_l = _acc;
        if (std::isinf(_o.beta)) {
            lp = 0.0;
        } else if (same) {
            // the swapped division is the same state
            lp = lse(lp, scan_prob(vs, lstate, prop, true, r, t));
            set(vs, prop, r, t);
        }
        if (static_cast<size_t>(t) >= par.size()) par.resize(t + 1, -1);
        par[t] = par[r];
        std::vector<int> part = up_part(par);
        double dS = eval(dS_l, _top ? nullptr : &part);
        double log_fwd = -std::log(static_cast<double>(B)) + _lab.log_open_prob(B) + lp;
        // reverse: the merge draws both groups uniformly; either order gives
        // this state if swapping the groups does
        double log_rev = -2.0 * std::log(static_cast<double>(B + 1)) + (same ? std::log(2.0) : 0.0);
        if (accept(dS, log_rev - log_fwd)) {
            keep(dS);
            ++_st.split;
        } else {
            all_to(vs, r);
            _lab.close(_lv, k);
            _h.restore_above(_l);
        }
    }

    // Merge: group a dissolves into group b, which keeps its label
    void merge_move() {
        size_t B = static_cast<size_t>(_lv.B());
        if (B < 2 || (_l == 0 && B <= _o.B_min)) return;
        std::vector<int> par = parents();
        int a, b;
        if (!draw_pair(a, b, par)) return;
        std::vector<int> first(_lv.members(a).begin(), _lv.members(a).end());
        std::vector<int> vs = first;
        vs.insert(vs.end(), _lv.members(b).begin(), _lv.members(b).end());
        std::sort(vs.begin(), vs.end());
        std::vector<char> in_a(_lv.N(), 0);
        for (int v : first) in_a[v] = 1;
        long k = _lab.label(_lv, a);
        bool same = _lab.same(_lv, a, b);
        _acc = 0.0;
        all_to(vs, b);
        _acc += _lab.close(_lv, k);
        double dS_l = _acc;
        double lp = 0.0;
        std::vector<char> orig(vs.size());
        if (!std::isinf(_o.beta)) {
            // reverse split: b is chosen, the new group gets the label of a,
            // and the last sweep gives back the two groups
            _lab.reopen(_lv, a, k);
            std::vector<char> lstate;
            launch(vs, b, a, lstate);
            for (size_t i = 0; i < vs.size(); ++i) orig[i] = in_a[vs[i]];
            lp = scan_prob(vs, lstate, orig, false, b, a);
            if (same) lp = lse(lp, scan_prob(vs, lstate, orig, true, b, a));
            all_to(vs, b);
            _lab.close(_lv, k);
        } else {
            for (size_t i = 0; i < vs.size(); ++i) orig[i] = in_a[vs[i]];
        }
        std::vector<int> part = up_part(par);
        double dS = eval(dS_l, _top ? nullptr : &part);
        double log_rev = -std::log(static_cast<double>(B - 1)) + _lab.log_open_prob(B - 1) + lp;
        double log_fwd = -2.0 * std::log(static_cast<double>(B)) + (same ? std::log(2.0) : 0.0);
        if (accept(dS, log_rev - log_fwd)) {
            keep(dS);
            ++_st.merge;
        } else {
            _lab.reopen(_lv, a, k);
            set(vs, orig, b, a);
            _h.restore_above(_l);
        }
    }

    // Merge a and b and split the union again into the same two groups: the
    // number of groups, their labels and their parent stay
    void mergesplit_move() {
        size_t B = static_cast<size_t>(_lv.B());
        if (B < 2) return;
        std::vector<int> par = parents();
        int a, b;
        if (!draw_pair(a, b, par)) return;
        std::vector<int> first(_lv.members(a).begin(), _lv.members(a).end());
        std::vector<int> vs = first;
        vs.insert(vs.end(), _lv.members(b).begin(), _lv.members(b).end());
        std::sort(vs.begin(), vs.end());
        std::vector<char> in_a(_lv.N(), 0);
        for (int v : first) in_a[v] = 1;
        bool same = _lab.same(_lv, a, b);
        _acc = 0.0;
        all_to(vs, b);
        std::vector<char> lstate, prop, orig(vs.size());
        launch(vs, b, a, lstate);
        for (size_t i = 0; i < vs.size(); ++i) orig[i] = in_a[vs[i]];
        double lp_prop = scan_sample(vs, b, a, prop);
        double dS_l = _acc;
        double lp_orig = 0.0;
        if (std::isinf(_o.beta)) {
            lp_prop = 0.0;
        } else {
            if (same) lp_prop = lse(lp_prop, scan_prob(vs, lstate, prop, true, b, a));
            lp_orig = scan_prob(vs, lstate, orig, false, b, a);
            if (same) lp_orig = lse(lp_orig, scan_prob(vs, lstate, orig, true, b, a));
            set(vs, prop, b, a);
        }
        double dS = eval(dS_l, nullptr);
        // the pair is drawn with the same probability before and after
        if (accept(dS, lp_orig - lp_prop)) {
            keep(dS);
            ++_st.mergesplit;
        } else {
            set(vs, orig, b, a);
            _h.restore_above(_l);
        }
    }
};

// Sweep of one level: node moves, then merges and splits if asked for
template <class H, class Lv, class Lab, class Rng>
void level_sweep(H& h, int l, Lv& lv, Lab& lab, Rng& rng, double c,
                 const Opts& o, Stats& st) {
    LevelSampler<H, Lv, Lab, Rng> s(h, l, lv, lab, rng, o, st);
    s.node_moves(c);
    if (o.multiflip) s.multiflip_moves();
}

}  // namespace rgt_nested

#endif
