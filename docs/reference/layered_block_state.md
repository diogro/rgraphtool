# Flat and nested layered stochastic block models

Construct, evaluate, and infer flat and hierarchical (nested) layered
stochastic block models (Peixoto 2015), supporting both the
conditionally independent layers model (`independent = TRUE`) and the
discrete edge-covariate model (`independent = FALSE`).

## Usage

``` r
layered_block_state(graph, layers, independent = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  weights = NULL, types = NULL, params = "microcanonical", present = NULL)
layered_description_length(state, lmemb = is.null(state$present),
  degree_prior = NULL)
minimize_layered_blockmodel_dl(graph, layers, independent = TRUE,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  B_min = 1L, B_max = Inf, refine = TRUE, epsilon = 1e-3,
  weights = NULL, types = NULL, params = "microcanonical",
  nthreads = NULL, present = NULL)
nested_layered_block_state(graph, layers, independent = TRUE, levels = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  weights = NULL, types = NULL, params = "microcanonical", present = NULL)
nested_layered_level_entropy(state, degree_prior = NULL)
nested_layered_description_length(state, degree_prior = NULL)
minimize_nested_layered_blockmodel_dl(graph, layers, independent = TRUE,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  B_min = 1L, B_max = Inf, refine = TRUE, epsilon = 1e-3,
  weights = NULL, types = NULL, params = "microcanonical",
  nthreads = NULL, present = NULL)
```

## Arguments

- graph:

  A graph created by
  [`graph_create`](https://diogro.github.io/rgraphtool/reference/graph.md).

- layers:

  Discrete edge layer labels: either a character scalar naming an edge
  property stored on `graph` or a numeric, integer, character, factor,
  or logical vector of length `graph_num_edges(graph)`.

- independent:

  If `TRUE` (default), fit the conditionally independent layers model
  (each layer has its own active vertices, degree sequence, and block
  edge counts conditioned on the shared partition). If `FALSE`, fit the
  edge-covariate model (a single collapsed topology and degree sequence
  with categorical layer labels per block pair).

- blocks:

  Optional 1-based integer group membership vector of length
  `graph_num_vertices(graph)`.

- levels:

  Optional non-empty list of 1-based integer label vectors for each
  hierarchy level.

- degree_corrected:

  Whether to use degree correction (`TRUE`) or the non-degree-corrected
  model (`FALSE`).

- degree_prior:

  Degree sequence hyperprior (`"distributed"` or `"uniform"`).

- state:

  A `rgraphtool_layered_block_state` or
  `rgraphtool_nested_layered_block_state` object.

- lmemb:

  Whether to include the layer-membership description length term
  (applicable when `independent = TRUE`). Defaults to `TRUE` when
  presence is inferred from the edges and `FALSE` when `present` was
  given, since given presence is not encoded.

- B_min, B_max:

  Minimum and maximum number of occupied level-0 groups.

- refine:

  Whether to run local refinement sweeps during minimization.

- epsilon:

  Convergence tolerance in nats.

- weights:

  Optional edge covariate values (same formats accepted by
  [`weighted_block_state`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md))
  for combined layered-weighted SBMs.

- types:

  Optional character vector of covariate distribution types (required
  when `weights` is supplied).

- params:

  Optional covariate hyperprior specification (default
  `"microcanonical"`).

- nthreads:

  Optional thread count override (defaults to
  [`rgraphtool_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.md)).

- present:

  Optional known per-layer vertex sets for the independent layers model:
  a logical matrix with one row per vertex and one column per layer
  (columns may be named by layer label). `NULL` (default) infers each
  layer's vertex set from its edges and encodes it (graph-tool's
  behaviour). When given, each layer is an SBM over its present vertices
  (which may have degree zero), presence is conditioned on rather than
  encoded, and the layer-membership term is dropped. Use it when vertex
  sets differ by design, e.g. genes measured in only some conditions.
  Every edge endpoint must be present in the edge's layer. Ignored when
  `independent = FALSE`.

## Details

All description lengths match graph-tool 3.9's `LayeredBlockState` and
`NestedBlockState(base_state=LayeredBlockState)` to machine precision
for directed and undirected graphs (including parallel edges within and
across layers, self-loops, isolated vertices, and blocks absent from
individual layers).

With `present` given, independent-layers description lengths are exactly
normalised over graphs on the given vertex sets. Blocks with no present
vertex in a layer still reserve block-pair edge counts, so the code is
slightly conservative (sums below one) in that case.

With edge weights, the weight hyperprior of the independent layers model
is pooled over layers: every (layer, block pair) weight distribution is
drawn from one shared hyperprior, as the block pairs are in the
edge-covariate model. Both models then leave the same summary statistics
unencoded, so their difference does not depend on the units of the
weights. This departs from graph-tool, which gives every layer its own
hyperprior and so shifts the independent-layers description length by
\\(C - 1)\log s\\ (exponential weights, \\C\\ layers) when weights are
multiplied by \\s\\. One offset remains for `"real-normal"` weights when
the top level holds a single block pair (always in a nested hierarchy; a
flat fit only at \\B = 1\\): the edge-covariate model then has a single
top-level weight sum, which has no spread to leave unencoded, so the
independent-minus-edge-covariate difference changes by \\-2\log s\\,
whatever the number of layers. Weights in natural, unit-free scales
(such as correlations) avoid the issue.

Layered states integrate directly with
[`block_membership`](https://diogro.github.io/rgraphtool/reference/block_state.md),
[`block_sizes`](https://diogro.github.io/rgraphtool/reference/block_state.md),
[`nested_levels`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
[`nested_project`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
[`nested_summary`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
[`plot_hierarchy`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md),
[`mcmc_sweep`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
[`mcmc_equilibrate`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
[`mcmc_anneal`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
[`sample_posterior`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
and
[`model_evidence`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md).

## Value

Flat constructors and minimizers return a
`rgraphtool_layered_block_state`; nested constructors and minimizers
return a `rgraphtool_nested_layered_block_state`. Description length
functions return a numeric scalar (or per-level numeric vector for
`nested_layered_level_entropy()`).

## References

Peixoto, T. P. (2015). Inferring the mesoscale structure of layered,
edge-valued, and time-varying networks. *Physical Review E* 92, 042807.

## See also

[`compare_layered_models`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md),
[`model_evidence`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md),
[`graph_set_edge_property`](https://diogro.github.io/rgraphtool/reference/graph.md),
`demo("layered_sbm")`

## Examples

``` r
set.seed(42)
g <- graph_create(10, directed = FALSE)
edges <- rbind(t(utils::combn(1:5, 2)), t(utils::combn(6:10, 2)),
               c(1, 6), c(2, 7), c(3, 8))
lay <- c(rep("within", 20), rep("across", 3))
graph_add_edges(g, edges)
st <- minimize_layered_blockmodel_dl(g, layers = lay, independent = TRUE)
st
#> <layered block state: degree-corrected, 2 independent layers, B = 1, description length 48.3846 nats>
nst <- minimize_nested_layered_blockmodel_dl(g, layers = lay,
                                             independent = TRUE)
nst
#> <nested layered block state: degree-corrected, 2 independent layers, 2 levels (+3 single-group padding), B = 1-1, description length 48.3846 nats>
```
