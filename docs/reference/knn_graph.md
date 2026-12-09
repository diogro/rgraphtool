# Exact k-Nearest-Neighbour Graphs

`knn_neighbors()` finds the `k` nearest neighbours of every row of a
numeric matrix by exact brute-force search. `knn_graph()` turns them
into an undirected simple graph with one vertex per row, for example to
fit a block model to points in an embedding.

## Usage

``` r
knn_neighbors(x, k = 15L, metric = c("euclidean", "cosine"), nthreads = NULL)

knn_graph(x, k = 15L, mode = c("union", "mutual"),
          metric = c("euclidean", "cosine"), nthreads = NULL)
```

## Arguments

- x:

  Numeric matrix (or data frame) with one row per point and no missing
  or infinite values.

- k:

  Number of neighbours per point, between 1 and `nrow(x) - 1`. A point
  is never its own neighbour.

- mode:

  How to symmetrize: `"union"` (default) links `i` and `j` when either
  is among the other's `k` nearest neighbours; `"mutual"` only when both
  are.

- metric:

  `"euclidean"` (default) or `"cosine"`, the cosine distance \\1 -
  \cos\theta\\. Cosine distance needs every row to have nonzero length.

- nthreads:

  Number of threads (`NULL` uses
  [`rgraphtool_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.md)).
  Results do not depend on the thread count.

## Value

`knn_neighbors()` returns a list with `index`, an `nrow(x) x k` integer
matrix of 1-based neighbour rows ordered from nearest to farthest, and
`distance`, the matching distances. Row names of `x` are kept.

`knn_graph()` returns an undirected `rgraphtool_graph` with `nrow(x)`
vertices and no self-loops or parallel edges. Each edge `(i, j)` has
`i < j`, edges are sorted by `i` then `j`, and the edge property
`"distance"` holds the distance between the two points. Row names of
`x`, if any, become the vertex property `"name"`.

## Details

The search compares every pair of rows, so it takes \\O(N^2 d)\\ time
for \\N\\ rows and \\d\\ columns and \\O(N k)\\ memory. It is exact, and
practical up to tens of thousands of rows. Ties are broken in favour of
the smaller row index.

The graph depends on `k`, `mode` and on how `x` was built (scaling,
number of components), none of which a block model fitted to the graph
can see. With `mode = "union"` vertex degrees are at least `k`; with
`"mutual"` they are at most `k` and some vertices may be isolated.

## See also

[`graph_create`](https://diogro.github.io/rgraphtool/reference/graph.md),
[`minimize_nested_blockmodel_dl`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md)

## Examples

``` r
set.seed(1)
x <- rbind(matrix(rnorm(100), 50, 2), matrix(rnorm(100, mean = 6), 50, 2))
nb <- knn_neighbors(x, k = 5)
dim(nb$index)
#> [1] 100   5
g <- knn_graph(x, k = 5)
g
#> rgraphtool graph (undirected, 100 vertices, 317 edges)
#>   edge props: distance (dbl)
#>   edges:
#>     1--3, 1--13, 1--28, 1--29, 1--35, 1--36, 1--46, 2--7, 2--27, 2--30, 2--38,
#>     2--41, 2--49, 3--13, 3--14, 3--24, 3--28, 3--29, 3--35, 3--36, ... (+297
#>     more)
head(graph_edge_property(g, "distance"))
#> [1] 0.2167983 0.2916801 0.9329788 0.3561144 0.7757335 0.2212696
```
