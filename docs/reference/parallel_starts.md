# Run Independent Starts in Parallel Processes

Evaluates `fun(1)`, ..., `fun(n)` – typically independent minimizations
from different random starts – in up to `cores` forked worker processes,
and returns the list of results. This is the engine behind the `cores`
argument of the minimizers and model comparisons that take `nruns`.

## Usage

``` r
parallel_starts(n, fun, cores = NULL, graph = NULL)
```

## Arguments

- n:

  Number of starts.

- fun:

  Function of the run index returning one result (for example a fitted
  state).

- cores:

  Number of worker processes; `NULL` uses
  `getOption("rgraphtool.cores", 1L)`. Forked workers are unavailable on
  Windows, where starts run sequentially with a warning.

- graph:

  Optional `rgraphtool_graph`. External pointers do not survive the
  return from a worker, so every graph object inside a result is
  replaced by `graph`.

## Value

A list of the `n` results, in run order.

## Details

With `n > 1`, a seed is drawn for every run before any run starts and
each run sets its own seed, so results are identical for any value of
`cores` (and the caller's random stream advances the same way). With
`n = 1` and `cores = 1` the function simply calls `fun(1)`. Workers run
with one rgraphtool thread (the parent's thread pool does not exist in a
forked child); total CPU use is therefore `cores` processes. Set
`OPENBLAS_NUM_THREADS=1` when using a multithreaded BLAS.

## Examples

``` r
g <- graph_create(30, directed = FALSE)
set.seed(1)
graph_add_edges(g, cbind(sample(30, 90, TRUE), sample(30, 90, TRUE)))
fits <- parallel_starts(3, function(run) minimize_blockmodel_dl(g), graph = g)
sapply(fits, block_description_length)
#> [1] 255.8595 255.8595 255.8595
```
