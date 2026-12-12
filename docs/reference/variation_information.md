# Compare two partitions of the same items

Similarity and distance measures between two partitions, computed from
their contingency table. These are the R counterparts of graph-tool
4.2's `variation_information()`, `mutual_information()`,
`reduced_mutual_information()`, `rand_index()`, `split_join_distance()`
and `contingency_graph()`, and return the same values.

## Usage

``` r
variation_information(x, y, norm = FALSE)
mutual_information(x, y, norm = FALSE, adjusted = FALSE,
  avg_method = c("arithmetic", "min", "max", "geometric"))
reduced_mutual_information(x, y, norm = FALSE,
  norm_method = c("asymmetric", "symmetric"))
rand_index(x, y, adjusted = FALSE)
split_join_distance(x, y, norm = FALSE)
contingency_graph(x, y)
```

## Arguments

- x, y:

  Group labels of the same items, as two vectors of equal length:
  integers, whole numbers, strings or factors. The labels are arbitrary:
  they need not be `1..B`, may have gaps or be negative, and the two
  vectors may use different labels. A missing label (`NA`) is an error.

- norm:

  If `TRUE`, return the normalized value (see Details).
  `mutual_information()` ignores it when `adjusted = TRUE`.

- adjusted:

  For `mutual_information()`, return the adjusted mutual information.
  For `rand_index()`, return the adjusted Rand index of Hubert and
  Arabie (ARI) instead of the plain Rand index.

- avg_method:

  The average of the two entropies that normalizes the adjusted mutual
  information. Used only when `adjusted = TRUE`.

- norm_method:

  The pseudo-normalization of the reduced mutual information. Used only
  when `norm = TRUE`.

## Details

Let \\m\_{rs}\\ be the number of items in group \\r\\ of `x` and group
\\s\\ of `y` (the contingency table), \\n_r = \sum_s m\_{rs}\\ and
\\n'\_s = \sum_r m\_{rs}\\ the group sizes, and \\N\\ the number of
items. Logarithms are natural. Only the nonzero cells of the table are
stored, so the cost is linear in \\N\\ whatever the number of groups
(except for the adjusted mutual information, see below).

**Variation of information** (Meila 2003), a metric on partitions:
\$\$VI(x, y) = -\frac{1}{N}\sum\_{rs}
m\_{rs}\left\[\ln\frac{m\_{rs}}{n_r} + \ln\frac{m\_{rs}}{n'\_s}\right\]
= H_x + H_y - 2\\MI(x, y).\$\$ With `norm = TRUE` it is divided by its
largest value \\\ln N\\.

**Mutual information**: \$\$MI(x, y) = \frac{1}{N}\sum\_{rs}
m\_{rs}\ln\frac{N m\_{rs}}{n_r n'\_s}.\$\$ With `norm = TRUE` it is
divided by \\(H_x + H_y)/2\\, where \\H_x = -\sum_r (n_r/N)\ln(n_r/N)\\
is the entropy of `x`. With `adjusted = TRUE` the result is the adjusted
mutual information (Vinh, Epps and Bailey 2009), \$\$AMI(x, y) =
\frac{MI(x, y) - E\[MI\]}{\mathrm{avg}(H_x, H_y) - E\[MI\]},\$\$ where
\\E\[MI\]\\ is the mean of the mutual information when the items of one
partition are permuted at random (a sum of hypergeometric terms over all
pairs of groups), and `avg` is the minimum, maximum, arithmetic or
geometric mean chosen by `avg_method`. As in graph-tool, a denominator
smaller than machine epsilon is replaced by machine epsilon. \\E\[MI\]\\
takes time proportional to \\\sum \min(a, b)\\ over the pairs of
distinct group sizes \\a\\ of `x` and \\b\\ of `y`, which is at most of
order \\N^{3/2}\\.

**Reduced mutual information** (Newman, Cantwell and Young 2020), which
subtracts from the mutual information the cost of transmitting the
contingency table: \$\$RMI(x, y) =
\frac{1}{N}\left\[\ln\frac{N!\prod\_{rs} m\_{rs}!}{\prod_r n_r! \prod_s
n'\_s!} - \ln\Omega(n, n')\right\],\$\$ where \\\Omega(n, n')\\ is the
number of contingency tables with the given row and column sums, in the
closed-form approximation of that paper. With `norm = TRUE` it is
divided by \\RMI(x, x)\\ (`"asymmetric"`) or by \\\[RMI(x, x) + RMI(y,
y)\]/2\\ (`"symmetric"`), so that identical partitions give one. The RMI
can be negative, and the pseudo-normalized value can exceed one for
different partitions: these are properties of the measure.

**Rand index** (Rand 1971), the fraction of the \\N(N-1)/2\\ pairs of
items on which the partitions agree (together in both, or apart in
both): \$\$RI(x, y) = 1 - \frac{\sum_r {n_r \choose 2} + \sum_s {n'\_s
\choose 2} - 2\sum\_{rs} {m\_{rs} \choose 2}}{{N \choose 2}}.\$\$ It
lies in \\\[0, 1\]\\ and is close to one for any two partitions with
many groups. With `adjusted = TRUE` the result is the **adjusted Rand
index** (Hubert and Arabie 1985), which subtracts the value expected for
random partitions with the same group sizes: \$\$ARI(x, y) =
\frac{\sum\_{rs}{m\_{rs} \choose 2} - E}{\frac{1}{2}\left\[ \sum_r {n_r
\choose 2} + \sum_s {n'\_s \choose 2}\right\] - E}, \qquad E =
\frac{\sum_r {n_r \choose 2}\sum_s {n'\_s \choose 2}}{{N \choose
2}}.\$\$ It is zero on average for unrelated partitions, one for
identical partitions, and can be negative. This is the index that
[`mclust::adjustedRandIndex()`](https://mclust-org.github.io/mclust/reference/adjustedRandIndex.html)
and `igraph::compare(method = "adjusted.rand")` return. The default,
`adjusted = FALSE`, is the plain index.

**Split-join distance** (van Dongen 2000), the number of items to move
to turn one partition into the other when groups may only be split or
joined: \$\$d(x, y) = 2N - \sum_r \max_s m\_{rs} - \sum_s \max_r
m\_{rs}.\$\$ With `norm = TRUE` it is divided by \\2N\\, which bounds
it. graph-tool has no normalized version.

**Degenerate cases.** The values are those of graph-tool. Without items,
the variation of information and the (reduced) mutual information are
`NaN`, both Rand indices are one and the split-join distance is zero.
The normalized variation of information of a single item is `NaN` (\\\ln
N = 0\\). When both partitions have a single group the normalized mutual
information is `NaN` (no entropy), the adjusted mutual information is
zero, and both Rand indices are one. The pseudo-normalized reduced
mutual information is `NaN` when its denominator is zero (for
`"asymmetric"`, when `x` has a single group), where graph-tool raises a
division error. When one partition is a single group or all singletons
and the other is not, the adjusted mutual information is zero divided by
zero up to rounding, and its value is not meaningful.

Differences from graph-tool: graph-tool ignores the items labelled `-1`
in the three information measures. Here `-1` is a label like any other
and `NA` is an error: drop the items to ignore from both vectors.

`contingency_graph()` returns the contingency table as a bipartite graph
with one vertex per group of `x`, then one per group of `y`, both in
order of first appearance, and an edge for every nonzero \\m\_{rs}\\.

## Value

A single number, except `contingency_graph()`, which returns an
undirected `rgraphtool_graph` with the vertex properties `label` (the
group label) and `partition` (`FALSE` for the groups of `x`, `TRUE` for
those of `y`), and the edge property `mrs` (the number of items in both
groups).

## References

Meila, M. (2003). Comparing clusterings by the variation of information.
In *Learning Theory and Kernel Machines*, 173-187. Springer.
doi:10.1007/978-3-540-45167-9_14

Vinh, N. X., Epps, J. and Bailey, J. (2009). Information theoretic
measures for clusterings comparison: is a correction for chance
necessary? *Proceedings of the 26th International Conference on Machine
Learning*, 1073-1080. doi:10.1145/1553374.1553511

Newman, M. E. J., Cantwell, G. T. and Young, J.-G. (2020). Improved
mutual information measure for clustering, classification, and community
detection. *Physical Review E* 101, 042304.
doi:10.1103/PhysRevE.101.042304

Rand, W. M. (1971). Objective criteria for the evaluation of clustering
methods. *Journal of the American Statistical Association* 66, 846-850.
doi:10.1080/01621459.1971.10482356

Hubert, L. and Arabie, P. (1985). Comparing partitions. *Journal of
Classification* 2, 193-218. doi:10.1007/BF01908075

van Dongen, S. (2000). Performance criteria for graph clustering and
Markov cluster experiments. Technical Report INS-R0012, Centrum voor
Wiskunde en Informatica.

## See also

[`partition_overlap`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md),
[`partition_overlap_center`](https://diogro.github.io/rgraphtool/reference/partition_overlap_center.md),
[`align_partition_labels`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md)

## Examples

``` r
set.seed(42)
x <- sample(10, 1000, replace = TRUE)
y <- x
y[1:200] <- sample(10, 200, replace = TRUE)   # y: x with 20% of the items moved
z <- sample(10, 1000, replace = TRUE)         # unrelated to x

variation_information(x, y)
#> [1] 1.651631
variation_information(x, y, norm = TRUE)
#> [1] 0.2390981

mutual_information(x, y)
#> [1] 1.470664
mutual_information(x, y, norm = TRUE)
#> [1] 0.6403993
mutual_information(x, y, adjusted = TRUE)
#> [1] 0.6337929
mutual_information(x, z, adjusted = TRUE)     # close to zero
#> [1] 0.003099358

reduced_mutual_information(x, y)
#> [1] 1.295069
reduced_mutual_information(x, y, norm = TRUE)
#> [1] 0.6416322

rand_index(x, y)
#> [1] 0.933998
rand_index(x, y, adjusted = TRUE)
#> [1] 0.6345317
rand_index(x, z)                              # high for unrelated partitions
#> [1] 0.8202022
rand_index(x, z, adjusted = TRUE)             # close to zero
#> [1] 0.001292204

split_join_distance(c(1, 1, 1, 2, 2, 2), c(1, 1, 2, 2, 3, 3))
#> [1] 3

# labels are arbitrary
rand_index(letters[x], y + 100L, adjusted = TRUE)
#> [1] 0.6345317

g <- contingency_graph(c("a", "a", "b", "b", "b"), c(1, 2, 2, 2, 2))
cbind(graph_edges(g), mrs = graph_edge_property(g, "mrs"))
#>      source target mrs
#> [1,]      1      3   1
#> [2,]      1      4   1
#> [3,]      2      4   3
graph_vertex_property(g, "label")
#> [1] "a" "b" "1" "2"
```
