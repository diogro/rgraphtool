// rgraphtool: priors for the number of edges E of a latent graph.
//
// Copyright (C) 2026 Diogo Melo
//
// This program is free software; you can redistribute it and/or modify it
// under the terms of the GNU Lesser General Public License as published by the
// Free Software Foundation; either version 3 of the License, or (at your
// option) any later version.
//
// rgt_edge_count_dl() returns -ln P(E). The kinds NONE to GEOMETRIC are those
// of graph-tool 4.2's entropy argument edge_count_dl (get_edge_count_dl() in
// blockmodel/entropy.hh). BETA_BINOMIAL is an rgraphtool addition: the
// connectance E / T has a Beta(a, b) prior, which is integrated out. T is the
// number of vertex pairs that can hold an edge.

#ifndef RGRAPHTOOL_EDGE_COUNT_PRIOR_H
#define RGRAPHTOOL_EDGE_COUNT_PRIOR_H

#include <cmath>
#include <limits>

enum RgtEdgeCountKind {
    RGT_EC_NONE = 0,
    RGT_EC_UNIFORM = 1,
    RGT_EC_ZIPF = 2,
    RGT_EC_LOG_STAR = 3,
    RGT_EC_POISSON = 4,
    RGT_EC_GEOMETRIC = 5,
    RGT_EC_BETA_BINOMIAL = 6
};

struct RgtEdgeCountPrior {
    int kind = RGT_EC_NONE;
    double aE = 1.0;          // mean of the Poisson
    double a = 1.0, b = 1.0;  // shapes of the Beta prior of the connectance
};

// Rissanen's universal code for the positive integers, as graph-tool's
// log_star_dl()
inline double rgt_log_star_dl(double n) {
    const double ln_c0 = 1.0526061909306299776;
    double S = ln_c0;
    double x = std::log2(n);
    while (x > 0) {
        S += std::log(2.0) * x;
        x = std::log2(x);
    }
    return S;
}

inline double rgt_edge_count_dl(const RgtEdgeCountPrior& p, double E, double T) {
    const double inf = std::numeric_limits<double>::infinity();
    switch (p.kind) {
    case RGT_EC_UNIFORM:
        return (E > T) ? inf : std::log1p(T);
    case RGT_EC_ZIPF:
        return std::log(E + 1.0) + std::log(E + 2.0);
    case RGT_EC_LOG_STAR:
        return rgt_log_star_dl(E + 1.0);
    case RGT_EC_POISSON:
        return std::lgamma(E + 1.0) - E * std::log(p.aE) + p.aE;
    case RGT_EC_GEOMETRIC:
        return (T <= 0) ? 0.0 : E * std::log1p(1.0 / T) + std::log1p(T);
    case RGT_EC_BETA_BINOMIAL: {
        if (E > T) return inf;
        double lchoose = std::lgamma(T + 1.0) - std::lgamma(E + 1.0) - std::lgamma(T - E + 1.0);
        double lb1 = std::lgamma(E + p.a) + std::lgamma(T - E + p.b) - std::lgamma(T + p.a + p.b);
        double lb0 = std::lgamma(p.a) + std::lgamma(p.b) - std::lgamma(p.a + p.b);
        return -(lchoose + lb1 - lb0);
    }
    default:
        return 0.0;
    }
}

#endif
