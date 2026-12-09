// Exact k-nearest neighbours by brute force, multithreaded over query points.
//
// Copyright (C) 2026 Diogo Melo
//
// This program is free software; you can redistribute it and/or modify it
// under the terms of the GNU Lesser General Public License as published by the
// Free Software Foundation; either version 3 of the License, or (at your
// option) any later version.
//
// Points are the rows of an N x d matrix. Each query costs O(N d), so the
// whole search is O(N^2 d): exact and fine up to tens of thousands of points.
// Ties are broken by the smaller index, so results do not depend on the
// number of threads.

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "parallel.h"

// [[Rcpp::export]]
Rcpp::List cpp_knn(const Rcpp::NumericMatrix& x, int k, bool cosine, int nthreads) {
    const size_t N = static_cast<size_t>(x.nrow());
    const size_t d = static_cast<size_t>(x.ncol());
    if (k < 1 || static_cast<size_t>(k) >= N)
        Rcpp::stop("k must be between 1 and nrow(x) - 1");
    const size_t K = static_cast<size_t>(k);

    // Row-major copy, so each point is contiguous. For cosine distance the
    // rows are scaled to unit length and squared Euclidean distance is
    // 2 (1 - cos).
    std::vector<double> pts(N * d);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < d; ++j)
            pts[i * d + j] = x(i, j);
    if (cosine) {
        for (size_t i = 0; i < N; ++i) {
            double s = 0;
            for (size_t j = 0; j < d; ++j)
                s += pts[i * d + j] * pts[i * d + j];
            if (!(s > 0))
                Rcpp::stop("cosine distance needs every row to have nonzero length");
            double inv = 1.0 / std::sqrt(s);
            for (size_t j = 0; j < d; ++j)
                pts[i * d + j] *= inv;
        }
    }

    std::vector<int> nn(N * K);
    std::vector<double> dist(N * K);

    rgt_parallel::parallel_for(N, nthreads, [&](int, size_t begin, size_t end) {
        // Max-heap on (squared distance, index): the top is the current
        // worst of the k best, and the pair order breaks ties by index.
        std::vector<std::pair<double, size_t>> heap;
        heap.reserve(K + 1);
        for (size_t i = begin; i < end; ++i) {
            heap.clear();
            const double* xi = &pts[i * d];
            for (size_t j = 0; j < N; ++j) {
                if (j == i)
                    continue;
                const double* xj = &pts[j * d];
                double s = 0;
                for (size_t c = 0; c < d; ++c) {
                    double diff = xi[c] - xj[c];
                    s += diff * diff;
                }
                std::pair<double, size_t> cand{s, j};
                if (heap.size() < K) {
                    heap.push_back(cand);
                    std::push_heap(heap.begin(), heap.end());
                } else if (cand < heap.front()) {
                    std::pop_heap(heap.begin(), heap.end());
                    heap.back() = cand;
                    std::push_heap(heap.begin(), heap.end());
                }
            }
            std::sort_heap(heap.begin(), heap.end());
            for (size_t r = 0; r < K; ++r) {
                nn[i * K + r] = static_cast<int>(heap[r].second) + 1;
                double s = heap[r].first;
                dist[i * K + r] = cosine ? s / 2.0 : std::sqrt(s);
            }
        }
    }, 16);

    Rcpp::IntegerMatrix idx_out(static_cast<int>(N), k);
    Rcpp::NumericMatrix dist_out(static_cast<int>(N), k);
    for (size_t i = 0; i < N; ++i)
        for (size_t r = 0; r < K; ++r) {
            idx_out(i, r) = nn[i * K + r];
            dist_out(i, r) = dist[i * K + r];
        }
    return Rcpp::List::create(Rcpp::Named("index") = idx_out,
                              Rcpp::Named("distance") = dist_out);
}
