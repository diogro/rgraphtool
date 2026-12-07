// rgraphtool - native R port of graph-tool
//
// Layer-membership description length of the independent-layer models
// (graph-tool 4.2: OverlapPartitionStats over the layers, entropy argument
// lmemb). Shared by the layered SBM and the layered planted-partition model.

#ifndef RGRAPHTOOL_LAYER_MEMB_H
#define RGRAPHTOOL_LAYER_MEMB_H

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

// Description length of the sets of layers ("mixtures") in which the vertices
// take part, given as sorted layer lists per vertex (empty for the vertices
// without edges, which are not counted):
//
//   sum_d ln multiset(binom(C, d), n_d) + ln binom(D + N - 1, N)
//     + ln N! - sum_b ln n_b!,
//
// with C the number of layers with edges, N the number of vertices with
// edges, n_d the number of them in d layers, D the largest d, and n_b the
// number with the set b; multiset(x, n) = binom(x + n - 1, n). It does not
// depend on the partition. graph-tool 3.9 keyed these statistics by layer
// instead of by vertex, which left the constant ln binom(2C - 1, C).
inline double rgt_layer_membership_dl(const std::vector<std::vector<int>>& v_layers,
                                      int C_active) {
    std::map<std::vector<int>, long> bhist;
    std::map<size_t, long> dhist;
    long N = 0;
    size_t D = 0;
    for (const auto& ls : v_layers) {
        if (ls.empty()) continue;
        ++N;
        ++bhist[ls];
        ++dhist[ls.size()];
        D = std::max(D, ls.size());
    }
    if (N == 0) return 0.0;
    auto lg1 = [](double n) { return std::lgamma(n + 1.0); };
    auto lbin = [&](double n, double k) {
        if (k <= 0 || k >= n) return 0.0;
        return lg1(n) - lg1(k) - lg1(n - k);
    };
    double S = 0.0;
    for (const auto& [d, nd] : dhist) {
        double x = lbin(static_cast<double>(C_active), static_cast<double>(d));
        if (x > 15.0)  // as graph-tool: approximation for a large binom(C, d)
            S += static_cast<double>(nd) * x - lg1(static_cast<double>(nd));
        else
            S += lbin(std::round(std::exp(x)) + static_cast<double>(nd) - 1.0,
                      static_cast<double>(nd));
    }
    S += lbin(static_cast<double>(D) + static_cast<double>(N) - 1.0,
              static_cast<double>(N)) + lg1(static_cast<double>(N));
    for (const auto& [b, nb] : bhist) S -= lg1(static_cast<double>(nb));
    return S;
}

#endif
