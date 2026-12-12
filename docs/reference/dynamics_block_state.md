# Network reconstruction from dynamics and behavior

Native C++ implementations of indirect network reconstruction from
dynamical time series and equilibrium behavioral snapshots (Peixoto
2019, 2024, 2025), supporting all 10 graph-tool dynamical/behavioral
models, L1 (Laplace), Gaussian, and quantized MDL weight/node priors,
joint flat/nested SBM community detection, and declarative L1
regularization path sweeps.

## Usage

``` r
pseudo_ising_block_state(s, graph = NULL, has_zero = FALSE,
  x = 1, x_range = c(-Inf, Inf), theta = 0, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

ising_glauber_block_state(s, graph = NULL, directed = TRUE, has_zero = FALSE,
  x = 1, x_range = c(-Inf, Inf), theta = 0, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

pseudo_cising_block_state(s, graph = NULL,
  x = 1, x_range = c(-Inf, Inf), theta = 0, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

cising_glauber_block_state(s, graph = NULL, directed = TRUE,
  x = 1, x_range = c(-Inf, Inf), theta = 0, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

epidemics_block_state(s, graph = NULL, directed = TRUE, exposed = FALSE,
  x = -0.5, x_range = c(-Inf, -1e-8), theta = -3, theta_range = c(-Inf, -1e-8),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

pseudo_normal_block_state(s = NULL, graph = NULL, fix_mean = FALSE,
  positive = TRUE, pslack = 1e-6,
  x = 0.1, x_range = c(-Inf, Inf), theta = c(0, 0),
  theta_range = list(c(-200, 200), c(-Inf, Inf)),
  xdelta = 1e-8, tdelta = c(1e-8, 1e-8),
  disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = c(1, 1), sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, cov = NULL, n_eff = NULL, mean = NULL,
  pl_weight = 1)

normal_glauber_block_state(s, graph = NULL, directed = TRUE, fix_mean = FALSE,
  x = 0.1, x_range = c(-Inf, Inf), theta = c(0, 0),
  theta_range = list(c(-200, 200), c(-Inf, Inf)),
  xdelta = 1e-8, tdelta = c(1e-8, 1e-8),
  disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = c(1, 1), sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

linear_normal_block_state(s, graph = NULL, directed = TRUE, self_loops = TRUE,
  x = 0.1, x_range = c(-Inf, Inf), theta = 0, theta_range = c(-200, 200),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  q_max = Inf)

pseudo_potts_block_state(s, f = NULL, q = NULL, graph = NULL,
  x = 1, x_range = c(-Inf, Inf), theta = NULL, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

potts_glauber_block_state(s, f = NULL, q = NULL, graph = NULL, directed = TRUE,
  x = 1, x_range = c(-Inf, Inf), theta = NULL, theta_range = c(-Inf, Inf),
  xdelta = 1e-8, tdelta = 1e-8, disable_xdist = FALSE, disable_tdist = FALSE,
  xl1 = 1, tl1 = 1, sbm = NULL, nested = TRUE, blocks = NULL,
  degree_corrected = TRUE, degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf)

dynamics_description_length(state, sbm = NULL, latent_edges = NULL,
  density = NULL, aE = NULL, xdist = NULL, tdist = NULL,
  xdist_uniform = NULL, tdist_uniform = NULL, xl1 = NULL, tl1 = NULL,
  normal = NULL, mu = NULL, sigma = NULL, breakdown = FALSE)

reconstruct_dynamics(state, niter = 25L, nsamples = 0L, burnin = 50L,
  thin = 2L, beta = Inf, k_cand = 20L, w_step = 0.25, t_step = 0.25,
  tol = 1e-4, threshold = 0.5, sbm = NULL, xdist = NULL, tdist = NULL,
  xl1 = NULL, tl1 = NULL, normal = NULL, mu = NULL, sigma = NULL,
  refresh_every = 3L, merge_split = TRUE, pold = 0.5, bisection = FALSE,
  pxu = 0.1, ptu = 0.1)

reconstruct_l1_path(state, xl1_values = c(0.25, 0.5, 1, 2, 5, 10),
  tl1 = 0.1, sbm = FALSE, niter = 20L, truth = NULL, k_cand = 20L,
  tol = 1e-4)

dynamics_precision_matrix(state)

dynamics_transmission_probs(state)
```

## Arguments

- s:

  An \\N \times M\\ numeric/integer matrix of node observations (or a
  list of \\N \times M_c\\ matrices representing independent time-series
  cascades or restarts). See Details for per-model value and
  preprocessing requirements.

- graph:

  Optional initial `rgraphtool_graph` with \\N\\ vertices. If `NULL`,
  reconstruction starts from an empty graph.

- directed:

  Whether the reconstructed graph is directed.

- has_zero:

  For Ising models, allow three-state spins `-1, 0, 1` instead of binary
  `-1, 1`.

- exposed:

  For epidemic models, use SEI/SEIR transitions where newly infected
  nodes transition from `0` (susceptible) to `-1` (exposed) before
  becoming `1` (infectious).

- fix_mean:

  For Gaussian models, center each vertex's observations to zero mean
  across samples.

- cov, n_eff, mean:

  For `pseudo_normal_block_state()`, sufficient statistics used instead
  of `s`: an `N x N` covariance matrix `cov`, the effective number of
  observations `n_eff`, and an optional mean vector (default zero, e.g.
  for regression residuals). Give exactly one of `s` or `cov`.

- pl_weight:

  For `pseudo_normal_block_state()`, weight on the pseudo-log-likelihood
  (default `1`, graph-tool's model). The pseudo-likelihood sums every
  vertex's conditional, so each edge's evidence is counted in both
  endpoint conditionals: adding an edge gains twice the Gaussian
  likelihood gain. With the quantized weight prior this admits a fixed
  share of null edges at any sample size (about 7.5% of null pairs in
  simulations). `pl_weight = 0.5` is the composite-likelihood correction
  and removed those false edges. The weight scales the data term of the
  description length, so description lengths are only comparable between
  states with the same `pl_weight`.

- positive, pslack:

  For `pseudo_normal_block_state()`, enforce strict diagonal dominance
  (positive definiteness) of the reconstructed precision matrix with
  margin `pslack`.

- f, q:

  For Potts models, the \\q \times q\\ spin interaction matrix
  (defaulting to the \\q \times q\\ identity) and number of discrete
  spin states \\q \ge 2\\.

- x, x_range:

  Initial edge weight(s) (scalar, edge property name, or vector) and
  allowed weight interval `c(xmin, xmax)`.

- theta, theta_range:

  Initial node parameters (scalar, length-`q_t` vector, or \\N \times
  q_t\\ matrix) and allowed bounds.

- xdelta, tdelta:

  Quantization precision parameters \\\Delta\\ for edge weights and node
  parameters.

- disable_xdist, disable_tdist:

  If `TRUE`, disable quantized MDL weight/node distributions and use
  continuous L1 (Laplace) regularization instead.

- xl1, tl1:

  L1 / Laplace scale parameter(s) \\\lambda\\ for edge weights and node
  parameters.

- sbm:

  Include the flat or nested SBM structural prior (`TRUE`) or
  reconstruct without community structure (`FALSE`).

- nested, blocks, degree_corrected, degree_prior, self_loops, q_max:

  SBM prior configuration options.

- state:

  A `rgraphtool_dynamics_block_state` (or
  `rgraphtool_dynamics_reconstruction` for precision/transmission
  helpers).

- latent_edges, density, aE, xdist, tdist, xdist_uniform, tdist_uniform,
  normal, mu, sigma:

  Prior and description-length component overrides matching graph-tool's
  `DynamicsBlockStateBase.entropy()`.

- breakdown:

  If `TRUE`, return a named list separating `total`, `nll`,
  `geom_prior`, `x_prior`, `t_prior`, and `sbm`.

- niter:

  Number of greedy MAP coordinate-descent / candidate-edge sweeps.

- nsamples, burnin, thin, beta:

  Optional posterior MCMC sampling controls (set `nsamples > 0` and
  finite `beta = 1` to collect posterior marginal edge probabilities and
  weight/parameter uncertainties).

- k_cand:

  Number of correlation-screened candidate partners per vertex for
  subquadratic scaling on larger networks.

- w_step, t_step:

  Random-walk proposal half-widths for finite-temperature edge weight
  and node parameter MCMC updates.

- tol:

  Stopping tolerance in nats for greedy MAP optimization.

- refresh_every:

  Active-set candidate refresh period (in greedy MAP iterations) using
  residual correlations, 2-hop neighbors, and SBM block proposals; set
  `0L` to keep initial candidates fixed.

- merge_split:

  If `TRUE` and `sbm = TRUE`, perform multilevel merge-split sweeps
  inside `DynBlockPrior` during greedy MAP optimization.

- pold:

  Probability, between 0 and 1, that a finite-temperature proposal for a
  weight or a node parameter takes one of the values already in use,
  drawn uniformly, instead of a random-walk step (for an added edge,
  instead of a uniform draw from the weight window). It applies only to
  values under the histogram prior (`xdist`, `tdist`), where values that
  are shared cost less; the proposal probability enters the acceptance,
  so every `pold` below 1 samples the same posterior (at 1 a new value
  only appears through the sweeps that move all the edges or nodes of a
  value together, or as the weight of the first edge). It corresponds to
  `pold / (pold + pnew)` in graph-tool, whose default is also one half.

- bisection:

  If `TRUE`, finite-temperature sampling also uses graph-tool's
  bisection sampler. It locates the minimum of the part of the
  description length that depends on one weight or node parameter, and
  draws a new value from an approximation of the conditional
  distribution built from the points evaluated on the way. Each weight
  and node parameter then gets two proposals per sweep, the random-walk
  step and a draw from the sampler, and an added edge draws its weight
  from the sampler instead of the uniform window. The sampled posterior
  is the same either way; only the mixing and the cost change. Each
  sampler takes about 12 evaluations of the likelihood of the end nodes,
  so a sweep took 5.6 times longer on a pseudo-Ising example with 30
  nodes and 500 samples, 3.3 times on a pseudo-normal one with 100 nodes
  and 300 samples, and 8 to 15 times on models of 20 nodes. It is worth
  this when the random walk seldom has a new value accepted (0.001 of
  the proposals in the pseudo-normal example, against 0.06 to 0.07 from
  the sampler), or when the weights start farther from their posterior
  than steps of `w_step` can cover in the sweeps available. It is not
  worth it when only the edge probabilities and the partition are
  wanted: in the pseudo-Ising example these agreed between chains
  without it, and the number of distinct weights mixed slowly with and
  without it. The default `FALSE` builds no sampler. The number built is
  returned as `nbisect`.

- pxu, ptu:

  Used only with `bisection = TRUE` (changing them without it gives a
  warning). Probability, between 0 and 1, that a value in use proposed
  alongside the bisection sampler (see `pold`) is drawn uniformly from
  the values in use (`pxu` for weights, `ptu` for node parameters);
  otherwise it is the value in use nearest to a draw from the sampler.
  Alongside the random walk the value in use is always drawn uniformly.
  The names and the default of 0.1 are graph-tool's.

- threshold:

  Marginal edge-probability threshold for the returned `graph`.

- xl1_values:

  Grid of L1 regularization strengths \\\lambda\\ swept with warm starts
  in `reconstruct_l1_path()`.

- truth:

  Optional ground-truth `rgraphtool_graph` or 2-column edgelist matrix
  used to compute precision, recall, F1, and ROC-AUC along the L1 path.

## Details

Input and preprocessing conventions by model family:

- **Ising** (`pseudo_ising_block_state`, `ising_glauber_block_state`):
  integer spins in `{-1, +1}` (or `{-1, 0, +1}` with `has_zero = TRUE`);
  continuous Ising models accept real values in `[-1, 1]`.

- **Epidemics** (`epidemics_block_state`): integer states with `0` =
  susceptible, `1` = infectious (and `-1` = exposed when
  `exposed = TRUE`; recovered states such as `2` are handled
  automatically). Edge weights \\x\_{ji} \le 0\\ encode transmission
  probabilities \\t\_{ji} = 1 - e^{x\_{ji}}\\ and node parameters
  \\\theta_i \le 0\\ encode spontaneous infection probabilities \\r_i =
  e^{\theta_i}\\.

- **Continuous Gaussian** (`pseudo_normal_block_state`,
  `normal_glauber_block_state`, `linear_normal_block_state`): real
  observations. For empirical financial or sensor time series, convert
  levels to stationary log-returns or first differences and standardize
  each variable to zero mean and unit variance before fitting.

- **Potts** (`pseudo_potts_block_state`, `potts_glauber_block_state`):
  integer categories in `0..(q - 1)`.

## Value

Constructors return a `rgraphtool_dynamics_block_state`.
`dynamics_description_length()` returns a scalar DL (or component
breakdown list). `reconstruct_dynamics()` returns a
`rgraphtool_dynamics_reconstruction` containing the inferred `edges`
data.frame, reconstructed `graph`, estimated `theta` and `theta_sd`,
updated `state`, and entropy trace. `reconstruct_l1_path()` returns a
`rgraphtool_l1_path` with ranked `summary`, per-lambda `fits`, and
BIC-selected `best_fit`. `dynamics_precision_matrix()` returns the
precision matrix, partial correlation matrix, `sigma`, and `mu`.
`dynamics_transmission_probs()` returns edge transmission probabilities
and per-node spontaneous infection probabilities.

## References

Peixoto, T. P. (2019). Network reconstruction and community detection
from dynamics. *Physical Review Letters* 123, 128301.
doi:10.1103/PhysRevLett.123.128301

Peixoto, T. P. (2025). Network reconstruction via the minimum
description length principle. *Physical Review X* 15, 011065.
doi:10.1103/PhysRevX.15.011065

## See also

[`simulate_ising`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
[`simulate_epidemics`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
[`simulate_normal_dynamics`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
[`simulate_potts`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
[`evaluate_edge_prediction`](https://diogro.github.io/rgraphtool/reference/predict_edges.md),
`demo("dynamics_reconstruction")`, `demo("empirical_dynamics")`

## Examples

``` r
set.seed(1)
g <- graph_create(8, directed = FALSE)
graph_add_edges(g, rbind(cbind(1:7, 2:8), c(8L, 1L)))
s <- simulate_ising(g, weights = 0.6, n_samples = 200L, burnin = 100L, thin = 2L)
st <- pseudo_ising_block_state(s, nested = FALSE, xdelta = 1e-4, tdelta = 1e-4)
rec <- reconstruct_dynamics(st, niter = 10L, xdist = FALSE, tdist = FALSE, sbm = TRUE)
rec
#> <rgraphtool_dynamics_reconstruction (pseudo_ising)>
#>   Inferred edges: 8 | Final DL: 867.7359 (NLL: 683.7808)
#>   Moves: 69 / 268 | Prior: sbm=TRUE, xdist=FALSE, xl1=1
```
