# Uncertain network reconstruction and latent Poisson multigraphs

Native C++ implementations of Bayesian network reconstruction from noisy
or uncertain measurements (Peixoto 2018) and erased Poisson multigraph
inference (Peixoto 2020), matching graph-tool's `MeasuredBlockState`,
`MixedMeasuredBlockState`, `UncertainBlockState`,
`LatentMultigraphBlockState`, and `latent_multigraph()`.

## Usage

``` r
measured_block_state(graph, n = NULL, x = NULL,
  n_default = 1L, x_default = 0L,
  fn_params = list(alpha = 1, beta = 1),
  fp_params = list(mu = 1, nu = 1),
  lp = NA_real_, lq = NA_real_,
  nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

mixed_measured_block_state(graph, n = NULL, x = NULL,
  n_default = 1L, x_default = 0L,
  fn_params = list(alpha = 1, beta = 1),
  fp_params = list(mu = 1, nu = 1),
  lq = NA_real_,
  nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

uncertain_block_state(graph, q = NULL, q_default = 0,
  nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

llr_block_state(graph, dyads, llr, llr_default = -Inf,
  log_lik_const = 0, nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

set_dyad_llr(state, llr, llr_default = state$def1)

latent_multigraph_block_state(graph, nested = TRUE, blocks = NULL,
  latent_weights = NULL, degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = is.null(type), q_max = Inf, type = NULL)

uncertain_description_length(state, sbm = TRUE, density = FALSE,
  aE = 1, breakdown = FALSE)

measured_error_posterior(state)

edge_probabilities(state, edges, log = TRUE, epsilon = 1e-8)

reconstruct_network(state, nsamples = 200L, burnin = 100L, thin = 1L,
  beta = 1, pedges = 0.5, ph = 0.1, hstep = 1,
  c = 1, d = 0.01, init_sbm = TRUE,
  collect_partitions = FALSE, threshold = 0.5,
  heat_bath = 0.5, epsilon = 1e-8,
  merge_split = TRUE, sbm_proposals = FALSE)

latent_multigraph(graph, epsilon = 1e-8, max_niter = 0L, type = NULL)
```

## Arguments

- graph:

  A graph created by
  [`graph_create`](https://diogro.github.io/rgraphtool/reference/graph.md).

- n, x:

  Total measurement trials \\n\_{ij}\\ and positive observations
  \\x\_{ij}\\ for each observed edge of `graph`, supplied as a numeric
  vector of length `graph_num_edges(graph)`, an edge property name, or
  `NULL` (defaulting to 1).

- n_default, x_default:

  Default measurement counts for unobserved dyads not listed in `graph`.

- fn_params:

  Named list `list(alpha, beta)` giving Beta prior parameters for the
  false-negative error rate \\p\\.

- fp_params:

  Named list `list(mu, nu)` giving Beta prior parameters for the
  false-positive error rate \\q\\.

- lp, lq:

  Optional fixed log error rates \\\ln p\\ and \\\ln q\\ (\\\le 0\\).
  Leave as `NA_real_` to integrate out unknown error rates under their
  Beta priors. `mixed_measured_block_state()` takes `lq` only: every
  dyad then shares the fixed false-positive rate \\q\\, the
  false-negative rates stay heterogeneous, and the hyperparameter moves
  of `reconstruct_network()` sample \\\alpha\\ and \\\beta\\ only.

- q:

  Extraneous edge probability estimates \\q\_{ij} \in \[0, 1\]\\ for
  observed edges of `graph`, given as a numeric vector, edge property
  name, or `NULL`.

- q_default:

  Default probability in \\\[0, 1\]\\ for unobserved dyads.

- dyads, llr:

  For `llr_block_state()`: a two-column matrix of 1-based vertex pairs
  and, for each, the log-likelihood ratio \\\ln P(\mathrm{data} \mid
  A\_{ij} = 1) - \ln P(\mathrm{data} \mid A\_{ij} = 0)\\ of the caller's
  own measurement model (for example per-dyad detection probabilities
  that depend on covariates). Unlike the other constructors, the edges
  of `graph` only set the starting latent network.

- llr_default:

  Log-likelihood ratio of dyads not listed in `dyads`; `-Inf` (the
  default) makes them impossible edges.

- log_lik_const:

  Optional \\\sum\_{ij} \ln P(\mathrm{data} \mid A\_{ij} = 0)\\, added
  so that `uncertain_description_length()` is the full negative
  log-likelihood; it does not affect sampling.

- nested:

  Whether to place a nested hierarchical SBM prior (`TRUE`) or a flat
  SBM prior (`FALSE`) on the latent multigraph.

- blocks:

  Optional initial partition: `NULL`, a length-\\N\\ integer vector, a
  hierarchy list, or a fitted block state.

- latent_edges, latent_weights:

  Optional initial latent multigraph edgelist (2-column matrix) and
  integer multiplicities. Defaults to the edges of `graph` with unit
  weight.

- degree_corrected:

  Whether the SBM prior is degree-corrected.

- degree_prior:

  Degree sequence hyperprior (`"distributed"` or `"uniform"`).

- self_loops:

  Whether self-loops are valid dyads in the latent graph. For
  `latent_multigraph_block_state()` they are on by default, and off when
  `type` is given.

- q_max:

  Maximum degree cached in the partition-count table.

- type:

  Optional bipartite vertex types: `NULL` (no constraint, the default),
  the name of a vertex property such as `"type"` from
  [`bipartite_graph()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  or a length-\\N\\ logical, 0/1, or two-level vector. When given, only
  cross-type pairs are dyads: unobserved same-type pairs carry no
  default measurements and can never become latent edges, SBM groups at
  every level hold a single type, the partition prior is a product over
  types, and the edge-count prior counts only cross-type group pairs, so
  the SBM description length equals
  [`bipartite_description_length()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
  /
  [`nested_bipartite_description_length()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
  for the same partition. Starting partitions must be type-pure; a
  single level is topped with one group per type when `nested = TRUE`,
  and `reconstruct_network(init_sbm = TRUE)` initializes from
  `minimize_(nested_)bipartite_blockmodel_dl()`. Requires
  `self_loops = FALSE`.

- state:

  A `rgraphtool_uncertain_block_state` object.

- sbm:

  Include the SBM prior description length (`TRUE`) or return only the
  measurement negative log-likelihood (`FALSE`).

- density:

  Include an optional Poisson edge-count density prior with mean `aE`.

- aE:

  Expected total number of edges when `density = TRUE`.

- breakdown:

  If `TRUE`, return a named list separating total, measurement, and SBM
  description lengths plus Beta posterior parameters.

- edges:

  Two-column matrix or data.frame of 1-based vertex pairs to query.

- log:

  Return log-probabilities (`TRUE`) or probabilities (`FALSE`).

- epsilon:

  Convergence tolerance for latent multiplicity summation or EM
  iteration. In `reconstruct_network()` it is the truncation tolerance
  of the heat-bath updates: the sum over multiplicities stops when a
  decreasing term adds less than this fraction of the total.

- heat_bath:

  For
  [`latent_poisson_block_state`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  only: the fraction of edge steps that draw a dyad's multiplicity from
  its exact conditional distribution, in place of a step of plus or
  minus one. Ignored by the other states.

- nsamples, burnin, thin:

  Number of posterior samples collected, burn-in sweeps discarded, and
  sweeps between consecutive samples.

- beta:

  Inverse MCMC temperature (default 1 for posterior sampling).

- pedges:

  Probability of performing an edge-multiplicity sweep versus an SBM
  partition sweep.

- merge_split:

  If `TRUE`, each partition sweep of `reconstruct_network()` ends with
  three proposals to merge two groups, split one, or merge two and split
  them again, as in graph-tool's `multiflip_mcmc_sweep()`. They sample
  the same posterior as the single-vertex moves and move whole groups at
  once. They are not made when `d = 0`, which keeps moves from creating
  groups. Counts of proposals and acceptances are returned in
  `merge_split`.

- sbm_proposals:

  If `TRUE`, the edge sweeps of `reconstruct_network()` choose the dyad
  that gains an edge as graph-tool's edge sampler does: one that already
  holds an edge (probability 0.25), otherwise a uniformly random dyad
  (0.25), otherwise a dyad drawn from the current block model, a pair of
  groups in proportion to the edges between them and a vertex in each in
  proportion to its degree plus one. If `FALSE`, the dyad is uniformly
  random. In both cases the reverse step takes an edge from a uniformly
  random dyad that holds one, and both sample the same posterior. With
  `TRUE`, one step in five also draws the new multiplicity of the dyad
  from a geometric distribution, as graph-tool does, so it can change by
  more than one. Half of the steps visit the dyads of `graph` in either
  case, and `latent_multigraph_block_state()` is not affected. Counts of
  proposals and acceptances are returned in `edge_proposals`: by the way
  the dyad was drawn (`edge`, `uniform`, `sbm`), and for the proposals
  that put an edge on a dyad without one (`new_edges`).

  The default is `FALSE`. Turn it on for a sparse network with many
  groups, where a uniformly random dyad is rarely a plausible edge: on a
  planted network of 600 vertices in 20 groups with 30% of the edges
  unobserved, 14.8% of the proposed new edges were accepted against
  6.1%, and the gain grows with the number of groups. Turn it on as well
  for a `"table"` measurement that forbids a multiplicity between two
  allowed ones when `heat_bath = 0`: steps of one edge cannot pass the
  forbidden value, and the geometric steps can. On a dense network, or
  one with a single group, it adds time (about 6% on a bipartite network
  of 14,300 dyads with 96% of them linked) and changes nothing else.

- ph, hstep:

  Hyperparameter move probability and proposal step size for
  `mixed_measured_block_state()`.

- c, d:

  SBM proposal mixing and empty-group creation parameters.

- init_sbm:

  If `TRUE` and `state` starts from a single-group partition, initialize
  the SBM hierarchy on the initial latent graph before MCMC.

- collect_partitions:

  If `TRUE`, return sampled SBM partitions in `partitions`.

- threshold:

  Marginal edge-probability threshold used to construct the returned
  `consensus_graph`.

- max_niter:

  Maximum EM iterations for `latent_multigraph()` (`0L` means run until
  `epsilon` convergence).

## Details

All four reconstruction models combine an exact dynamic-edge flat or
nested SBM prior with a measurement likelihood over observed dyads:

- `measured_block_state()`: repeated binary observations \\(n\_{ij},
  x\_{ij})\\ with unknown Beta-prior or fixed homogeneous false-negative
  (\\p\\) and false-positive (\\q\\) rates.

- `mixed_measured_block_state()`: heterogeneous per-dyad Beta-Binomial
  error rates with joint hyperparameter MCMC over \\(\alpha, \beta, \mu,
  \nu)\\.

- `uncertain_block_state()`: extraneous per-edge probability estimates
  \\q\_{ij}\\ and default non-edge probability
  \\q\_{\mathrm{default}}\\.

- `llr_block_state()`: any measurement model whose likelihood factorises
  over dyads, given as per-dyad log-likelihood ratios. `set_dyad_llr()`
  replaces the ratios of an existing state (for example between Gibbs
  updates of the measurement model's parameters), keeping its latent
  network and partition.

- `latent_multigraph_block_state()`: Bayesian posterior over latent edge
  multiplicities and self-loops conditioned on an erased simple graph.

`latent_multigraph()` implements the fast \\O(V + E)\\
Expectation-Maximization algorithm of Peixoto (2020) for
maximum-likelihood expected edge and self-loop multiplicities.

With `type`, `latent_multigraph_block_state()` and `latent_multigraph()`
treat the graph as bipartite (an rgraphtool extension). The Bayesian
state samples multiplicities on the observed cross-type edges under the
bipartite SBM prior, with no self-loops. The EM fits \\\lambda\_{ij} =
\theta_i \theta_j\\ over cross-type dyads only: there is no self-loop
term, no self-loop rows are returned, and \\\theta\\ is normalised
within each type.

[`latent_poisson_block_state`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
generalises these states to latent multiplicities scored by a per-dyad
measurement.

## Value

Constructors return a `rgraphtool_uncertain_block_state`.
`uncertain_description_length()` returns a numeric scalar (or breakdown
list). `measured_error_posterior()` returns Beta posterior parameters,
means, and standard deviations for \\p\\ and \\q\\.
`edge_probabilities()` returns a numeric vector of conditional (log-)
probabilities. `reconstruct_network()` returns a
`rgraphtool_reconstruction` containing posterior marginal edge
probabilities (`edges`), a thresholded `consensus_graph`, the final
`state`, posterior error-rate traces (`p_samples`/`q_samples` for
`measured_block_state()`; `h_samples`, a matrix of sampled \\(\alpha,
\beta, \mu, \nu)\\, for `mixed_measured_block_state()`), and entropy
history. `latent_multigraph()` returns a `rgraphtool_latent_multigraph`
with expected edge and self-loop weights (`edges`), vertex propensities
`theta_out`/`theta_in`, and convergence diagnostics.

## References

Peixoto, T. P. (2018). Reconstructing networks with unknown and
heterogeneous errors. *Physical Review X* 8, 041011.
doi:10.1103/PhysRevX.8.041011

Peixoto, T. P. (2020). Latent Poisson models for networks with
heterogeneous density. *Physical Review E* 102, 012309.
doi:10.1103/PhysRevE.102.012309

## See also

[`predict_edges`](https://diogro.github.io/rgraphtool/reference/predict_edges.md),
[`evaluate_edge_prediction`](https://diogro.github.io/rgraphtool/reference/predict_edges.md),
[`latent_closure_block_state`](https://diogro.github.io/rgraphtool/reference/latent_closure_block_state.md),
`demo("uncertain_reconstruction")`

## Examples

``` r
g <- graph_create(8, directed = FALSE)
e <- rbind(t(combn(1:4, 2)), t(combn(5:8, 2)), c(4, 5))
graph_add_edges(g, e, properties = list(n = rep(3, nrow(e)), x = rep(3, nrow(e))))
st <- measured_block_state(g, n = "n", x = "x", n_default = 3L, x_default = 0L)
uncertain_description_length(st)
#> [1] 32.68894
em <- latent_multigraph(g)
head(em$edges)
#>   from to   weight is_self_loop
#> 1    1  2 1.253635        FALSE
#> 2    1  3 1.253635        FALSE
#> 3    1  4 1.456230        FALSE
#> 4    2  3 1.253635        FALSE
#> 5    2  4 1.456230        FALSE
#> 6    3  4 1.456230        FALSE
```
