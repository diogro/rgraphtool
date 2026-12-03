# Weighted latent networks: latent Poisson multigraphs with a measurement

A latent multigraph with integer multiplicities \\w\_{ij} \ge 0\\ under
the exact multigraph SBM prior (flat or nested, optionally bipartite),
observed through a per-dyad log-likelihood \\\ell\_{ij}(w\_{ij})\\ of
the data given the multiplicity. Unlike
[`llr_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
and the measured states, which see only whether \\w\_{ij} \> 0\\, every
change of multiplicity is scored, so the posterior carries edge weights
as well as edges.

This state is an rgraphtool extension with no counterpart in graph-tool
3.9.

## Usage

``` r
dyad_measurement(family = c("erased", "binary", "table",
                            "poisson", "detection", "negbin"),
  dyads, llr = NULL, table = NULL,
  count = NULL, detected = NULL, exposure = NULL,
  occasion = NULL, shape = NULL, fp_rate = NULL,
  default = NULL, default_exposure = NULL,
  log_lik_const = 0)

latent_poisson_block_state(graph, measurement, nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

set_dyad_measurement(state, ...)

edge_multiplicity_probabilities(state, edges, w_max = 10L, log = FALSE,
  epsilon = 1e-8)

multiplicity_marginals(x)

# S3 method for class 'rgraphtool_dyad_measurement'
print(x, ...)
```

## Arguments

- family:

  The measurement family (see Details).

- dyads:

  A two-column matrix or data frame of 1-based vertex pairs: the dyads
  that carry data. Each dyad is listed once, except in the count
  families (`"poisson"`, `"detection"`, `"negbin"`), where each row is
  one sampling occasion and a dyad has one row per occasion.

- llr:

  For `"binary"`: one log-likelihood ratio \\\ln P(\mathrm{data} \mid
  w\_{ij} \> 0) - \ln P(\mathrm{data} \mid w\_{ij} = 0)\\ per row of
  `dyads`. `Inf` forces an edge and `-Inf` forbids one.

- table:

  For `"table"`: a list with one numeric vector per row of `dyads`,
  holding \\\ell\_{ij}(0), \ell\_{ij}(1), \dots\\, or a matrix with one
  row per dyad. Values are finite or `-Inf`. A dyad cannot exceed the
  last multiplicity of its vector.

- count:

  For `"poisson"` and `"negbin"`: the number of events recorded on each
  row, a whole number. `"detection"` takes `count > 0` when `detected`
  is not given.

- detected:

  For `"detection"`: whether the dyad was recorded on each row.

- exposure:

  For the count families: the non-negative exposure \\\varepsilon\\ of
  each row, 1 by default. A row with zero exposure cannot hold a count.

- occasion:

  Optional occasion labels for the count families, used only to check
  that no dyad has two rows for the same occasion.

- shape:

  For `"negbin"`: the negative binomial shape \\\phi \> 0\\.

- fp_rate:

  For the count families: what a dyad with \\w = 0\\ produces. A
  false-positive rate \\q \ge 0\\ per unit exposure for `"poisson"` and
  `"negbin"`, and a false-positive probability \\0 \le q \< 1\\ per
  occasion for `"detection"`. The default 0 means that a dyad with any
  record is an edge.

- default:

  What dyads not listed in `dyads` get. `"binary"`: a log-likelihood
  ratio, `-Inf` by default (never an edge), as in
  [`llr_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).
  `"table"`: a vector \\\ell(0), \ell(1), \dots\\ with a finite first
  value, or `NULL` for no data, i.e. \\\ell \equiv 0\\ at every
  multiplicity. Not used by `"erased"` or the count families.

- default_exposure:

  For the count families: the exposures of the occasions on which every
  unlisted dyad was looked for and not recorded, one value per occasion.
  `NULL` (the default) means unlisted dyads carry no data.

- log_lik_const:

  Terms of the log-likelihood that do not depend on the multiplicities,
  added so that
  [`uncertain_description_length()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  is the full negative log-likelihood. It does not affect sampling.

- graph:

  A graph created by
  [`graph_create`](https://diogro.github.io/rgraphtool/reference/graph.md).
  Its edges set the starting latent network unless `latent_edges` is
  given.

- measurement:

  A measurement from `dyad_measurement()`.

- nested, blocks, degree_corrected, degree_prior, q_max, type:

  As in
  [`llr_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).

- latent_edges, latent_weights:

  The starting latent multigraph: a two-column matrix and integer
  multiplicities (default 1). By default the listed dyads for `"erased"`
  and the edges of `graph` otherwise. For the count families the default
  is one edge of multiplicity 1 on each dyad with a record. The start
  must be possible under the measurement.

- self_loops:

  Whether self-loops are valid dyads.

- state:

  A state from `latent_poisson_block_state()`.

- ...:

  For `set_dyad_measurement()`: named arguments of `dyad_measurement()`
  to replace, any except `family`, `dyads` and `occasion`. Ignored by
  [`print()`](https://rdrr.io/r/base/print.html).

- edges:

  A two-column matrix or data frame of 1-based vertex pairs to query.

- w_max:

  The largest multiplicity to report.

- log:

  Whether to return log-probabilities.

- epsilon:

  The normalising sum over multiplicities above `w_max` stops when a
  term adds less than this relative amount.

- x:

  A measurement for [`print()`](https://rdrr.io/r/base/print.html). For
  `multiplicity_marginals()`, the result of
  [`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  on a latent Poisson state.

## Details

The measurement entropy is \\-\[\mathrm{log\\lik\\const} + \sum\_{ij}
\ell\_{ij}(w\_{ij})\]\\, summed over every dyad, and a move \\w\_{ij}
\to w'\_{ij}\\ changes it by \\-\[\ell\_{ij}(w'\_{ij}) -
\ell\_{ij}(w\_{ij})\]\\. Families:

- `"erased"`:

  Deterministic erasure. A listed dyad is an observed edge and has \\w
  \> 0\\; an unlisted dyad has \\w = 0\\; unobserved self-loops are free
  when `self_loops = TRUE`. This reproduces
  [`latent_multigraph_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).

- `"binary"`:

  \\\ell(w) = r\_{ij}\\ for \\w \> 0\\ and \\\ell(0) = 0\\, with
  \\r\_{ij}\\ the dyad's log-likelihood ratio. This reproduces
  [`llr_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).

- `"table"`:

  \\\ell\_{ij}(w)\\ given directly for \\w = 0, \dots, W\_{ij}\\, and
  \\-\infty\\ above \\W\_{ij}\\. Any measurement model that factorises
  over dyads can be passed this way.

- `"poisson"`:

  Counts \\n\_{ijt}\\ on occasions \\t\\ with exposure
  \\\varepsilon\_{ijt}\\. Given \\w\_{ij} \> 0\\ the count is Poisson
  with mean \\w\_{ij} \varepsilon\_{ijt}\\, and given \\w\_{ij} = 0\\ it
  is Poisson with mean \\q \varepsilon\_{ijt}\\. The multiplicity is the
  rate per unit exposure.

- `"negbin"`:

  As `"poisson"`, but given \\w\_{ij} \> 0\\ the count is negative
  binomial with mean \\w\_{ij} \varepsilon\_{ijt}\\ and shape \\\phi\\,
  i.e. variance \\\mu + \mu^2 / \phi\\. A dyad with \\w\_{ij} = 0\\
  stays Poisson with mean \\q \varepsilon\_{ijt}\\.

- `"detection"`:

  Presence or absence on each occasion. Given \\w\_{ij} \> 0\\ the dyad
  is recorded with probability \\1 - \exp(-w\_{ij}
  \varepsilon\_{ijt})\\, and given \\w\_{ij} = 0\\ with probability
  \\q\\.

The count families add the terms that do not depend on the
multiplicities to `log_lik_const` themselves, so that the measurement
entropy is the full negative log-likelihood of the records.

[`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
mixes two kinds of edge step for this state. A fraction `heat_bath`
(default 0.5) are heat-bath updates, which pick a dyad and draw its
multiplicity from the exact conditional distribution given the partition
and every other multiplicity, so that a multiplicity in the hundreds is
reached in one step. The rest change one multiplicity by one. The
conditional is summed over \\w = 0, 1, \dots\\ until a decreasing term
adds less than `epsilon` of the total, which cuts an upper tail of about
that mass.

`set_dyad_measurement()` replaces parameters or data of the measurement
(e.g. `shape`, `fp_rate` or `exposure`) and keeps the latent network and
the partition. An outer loop can therefore alternate
[`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
with updates of the measurement parameters. The replacement is refused
when the current latent network is impossible under it.

`edge_multiplicity_probabilities()` gives the exact conditional
distribution of \\w\_{ij}\\ for each queried dyad, given the partition
and every other multiplicity of the state. Its first column equals one
minus
[`edge_probabilities`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).
`multiplicity_marginals()` gives the posterior marginals collected by
[`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
with one row per listed dyad followed by any other dyad that held an
edge in a sample.

The state works with
[`uncertain_description_length`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
[`edge_probabilities`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
(the exact conditional probability that \\w\_{ij} \> 0\\) and
[`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
whose `mean_weight` and `sd_weight` columns are the posterior mean and
standard deviation of the multiplicity.

## Value

`dyad_measurement()` returns a `rgraphtool_dyad_measurement`.
`latent_poisson_block_state()` returns a
`rgraphtool_uncertain_block_state`, and so does
`set_dyad_measurement()`. `edge_multiplicity_probabilities()` returns a
matrix with one row per queried dyad and columns `w0`, ..., `w<w_max>`.
Rows sum to less than one when multiplicities above `w_max` have mass.
`multiplicity_marginals()` returns a data frame with columns `from`,
`to`, `p_edge` (the posterior probability that \\w \> 0\\), `mean_w` and
`sd_w`.

## See also

[`llr_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
[`latent_multigraph_block_state`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
[`reconstruct_network`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
`demo("weighted_reconstruction")`

## Examples

``` r
# counts on four dyads of a 2 x 2 bipartite network, Poisson with mean
# w * 1.5 given the latent multiplicity w, tabulated for w = 0..6
g <- bipartite_graph(matrix(1, 2, 2), weight_mode = "binary")
dy <- cbind(c(1, 2, 1, 2), c(3, 3, 4, 4))
n <- c(0, 2, 5, 0)
tab <- lapply(n, function(k) dpois(k, pmax(0:6 * 1.5, 0.01), log = TRUE))
m <- dyad_measurement("table", dy, table = tab)
st <- latent_poisson_block_state(g, m, type = "type",
  latent_edges = dy[n > 0, ], latent_weights = c(1L, 3L))
set.seed(1)
rec <- reconstruct_network(st, nsamples = 200, burnin = 100)
rec$edges
#>   from to  prob mean_weight sd_weight
#> 1    1  4 1.000       2.420 1.1240996
#> 2    2  3 1.000       1.350 0.6144103
#> 3    2  4 0.175       0.210 0.4958831
#> 4    1  3 0.160       0.265 0.7647058

# the same counts through the poisson family, with false positives at rate
# 0.01 and the shape of a negative binomial replaced along the way
m <- dyad_measurement("poisson", dy, count = n, exposure = rep(1.5, 4),
                      fp_rate = 0.01)
st <- latent_poisson_block_state(g, m, type = "type")
rec <- reconstruct_network(st, nsamples = 200, burnin = 100)
multiplicity_marginals(rec)
#>   from to p_edge mean_w      sd_w
#> 1    1  3   0.20  0.225 0.4736824
#> 2    2  3   1.00  1.245 0.4527416
#> 3    1  4   1.00  2.440 1.2395160
#> 4    2  4   0.24  0.285 0.5863233
edge_multiplicity_probabilities(rec$state, dy, w_max = 5)
#>                w0         w1          w2          w3           w4           w5
#> [1,] 9.205880e-01 0.06950511 0.007754344 0.001845576 0.0002412913 5.537763e-05
#> [2,] 7.456729e-04 0.84448331 0.125619798 0.021022174 0.0066711909 1.090242e-03
#> [3,] 2.427392e-10 0.27490493 0.327144436 0.184770595 0.1389871993 4.436336e-02
#> [4,] 9.205880e-01 0.06950511 0.007754344 0.001845576 0.0002412913 5.537763e-05
m <- dyad_measurement("negbin", dy, count = n, exposure = rep(1.5, 4),
                      shape = 2, fp_rate = 0.01)
st <- latent_poisson_block_state(g, m, type = "type")
st <- set_dyad_measurement(st, shape = 0.5)
uncertain_description_length(st)
#> [1] 9.278677
```
