\name{uncertain_block_state}
\alias{measured_block_state}
\alias{mixed_measured_block_state}
\alias{uncertain_block_state}
\alias{latent_multigraph_block_state}
\alias{llr_block_state}
\alias{set_dyad_llr}
\alias{uncertain_description_length}
\alias{measured_error_posterior}
\alias{edge_probabilities}
\alias{reconstruct_network}
\alias{latent_multigraph}
\alias{print.rgraphtool_uncertain_block_state}
\alias{print.rgraphtool_reconstruction}
\alias{print.rgraphtool_latent_multigraph}
\title{Uncertain network reconstruction and latent Poisson multigraphs}
\usage{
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
}
\arguments{
  \item{graph}{A graph created by \code{\link{graph_create}}.}
  \item{n, x}{Total measurement trials \eqn{n_{ij}} and positive observations
  \eqn{x_{ij}} for each observed edge of \code{graph}, supplied as a numeric
  vector of length \code{graph_num_edges(graph)}, an edge property name, or
  \code{NULL} (defaulting to 1).}
  \item{n_default, x_default}{Default measurement counts for unobserved dyads
  not listed in \code{graph}.}
  \item{fn_params}{Named list \code{list(alpha, beta)} giving Beta prior
  parameters for the false-negative error rate \eqn{p}.}
  \item{fp_params}{Named list \code{list(mu, nu)} giving Beta prior parameters
  for the false-positive error rate \eqn{q}.}
  \item{lp, lq}{Optional fixed log error rates \eqn{\ln p} and \eqn{\ln q}
  (\eqn{\le 0}). Leave as \code{NA_real_} to integrate out unknown error rates
  under their Beta priors. \code{mixed_measured_block_state()} takes
  \code{lq} only: every dyad then shares the fixed false-positive rate
  \eqn{q}, the false-negative rates stay heterogeneous, and the
  hyperparameter moves of \code{reconstruct_network()} sample \eqn{\alpha}
  and \eqn{\beta} only.}
  \item{q}{Extraneous edge probability estimates \eqn{q_{ij} \in [0, 1]} for
  observed edges of \code{graph}, given as a numeric vector, edge property
  name, or \code{NULL}.}
  \item{q_default}{Default probability in \eqn{[0, 1]} for unobserved dyads.}
  \item{dyads, llr}{For \code{llr_block_state()}: a two-column matrix of
  1-based vertex pairs and, for each, the log-likelihood ratio
  \eqn{\ln P(\mathrm{data} \mid A_{ij} = 1) - \ln P(\mathrm{data} \mid A_{ij} = 0)}
  of the caller's own measurement model (for example per-dyad detection
  probabilities that depend on covariates). Unlike the other constructors,
  the edges of \code{graph} only set the starting latent network.}
  \item{llr_default}{Log-likelihood ratio of dyads not listed in
  \code{dyads}; \code{-Inf} (the default) makes them impossible edges.}
  \item{log_lik_const}{Optional \eqn{\sum_{ij} \ln P(\mathrm{data} \mid A_{ij} = 0)},
  added so that \code{uncertain_description_length()} is the full negative
  log-likelihood; it does not affect sampling.}
  \item{nested}{Whether to place a nested hierarchical SBM prior (\code{TRUE})
  or a flat SBM prior (\code{FALSE}) on the latent multigraph.}
  \item{blocks}{Optional initial partition: \code{NULL}, a length-\eqn{N}
  integer vector, a hierarchy list, or a fitted block state.}
  \item{latent_edges, latent_weights}{Optional initial latent multigraph
  edgelist (2-column matrix) and integer multiplicities. Defaults to the edges
  of \code{graph} with unit weight.}
  \item{degree_corrected}{Whether the SBM prior is degree-corrected.}
  \item{degree_prior}{Degree sequence hyperprior (\code{"distributed"} or
  \code{"uniform"}).}
  \item{self_loops}{Whether self-loops are valid dyads in the latent graph.
  For \code{latent_multigraph_block_state()} they are on by default, and off
  when \code{type} is given.}
  \item{q_max}{Maximum degree cached in the partition-count table.}
  \item{type}{Optional bipartite vertex types: \code{NULL} (no constraint,
  the default), the name of a vertex property such as \code{"type"} from
  \code{bipartite_graph()}, or a length-\eqn{N} logical, 0/1, or two-level
  vector. When given, only cross-type pairs are dyads: unobserved same-type
  pairs carry no default measurements and can never become latent edges, SBM
  groups at every level hold a single type, the partition prior is a product
  over types, and the edge-count prior counts only cross-type group pairs, so
  the SBM description length equals \code{bipartite_description_length()} /
  \code{nested_bipartite_description_length()} for the same partition. Starting
  partitions must be type-pure; a single level is topped with one group per
  type when \code{nested = TRUE}, and \code{reconstruct_network(init_sbm =
  TRUE)} initializes from \code{minimize_(nested_)bipartite_blockmodel_dl()}.
  Requires \code{self_loops = FALSE}.}
  \item{state}{A \code{rgraphtool_uncertain_block_state} object.}
  \item{sbm}{Include the SBM prior description length (\code{TRUE}) or return
  only the measurement negative log-likelihood (\code{FALSE}).}
  \item{density}{Include an optional Poisson edge-count density prior with mean
  \code{aE}.}
  \item{aE}{Expected total number of edges when \code{density = TRUE}.}
  \item{breakdown}{If \code{TRUE}, return a named list separating total,
  measurement, and SBM description lengths plus Beta posterior parameters.}
  \item{edges}{Two-column matrix or data.frame of 1-based vertex pairs to query.}
  \item{log}{Return log-probabilities (\code{TRUE}) or probabilities
  (\code{FALSE}).}
  \item{epsilon}{Convergence tolerance for latent multiplicity summation or EM
  iteration. In \code{reconstruct_network()} it is the truncation tolerance
  of the heat-bath updates: the sum over multiplicities stops when a
  decreasing term adds less than this fraction of the total.}
  \item{heat_bath}{For \code{\link{latent_poisson_block_state}} only: the
  fraction of edge steps that draw a dyad's multiplicity from its exact
  conditional distribution, in place of a step of plus or minus one. Ignored
  by the other states.}
  \item{nsamples, burnin, thin}{Number of posterior samples collected, burn-in
  sweeps discarded, and sweeps between consecutive samples.}
  \item{beta}{Inverse MCMC temperature (default 1 for posterior sampling).}
  \item{pedges}{Probability of performing an edge-multiplicity sweep versus an
  SBM partition sweep.}
  \item{merge_split}{If \code{TRUE}, each partition sweep of
  \code{reconstruct_network()} ends with three proposals to merge two groups,
  split one, or merge two and split them again, as in graph-tool's
  \code{multiflip_mcmc_sweep()}. They sample the same posterior as the
  single-vertex moves and move whole groups at once. They are not made when
  \code{d = 0}, which keeps moves from creating groups. Counts of proposals
  and acceptances are returned in \code{merge_split}.}
  \item{sbm_proposals}{If \code{TRUE}, the edge sweeps of
  \code{reconstruct_network()} choose the dyad that gains an edge as
  graph-tool's edge sampler does: one that already holds an edge
  (probability 0.25), otherwise a uniformly random dyad (0.25), otherwise a
  dyad drawn from the current block model, a pair of groups in proportion to
  the edges between them and a vertex in each in proportion to its degree
  plus one. If \code{FALSE}, the dyad is uniformly random. In both cases the
  reverse step takes an edge from a uniformly random dyad that holds one,
  and both sample the same posterior. With \code{TRUE}, one step in five
  also draws the new multiplicity of the dyad from a geometric distribution,
  as graph-tool does, so it can change by more than one. Half of the steps
  visit the dyads of \code{graph} in either case, and
  \code{latent_multigraph_block_state()} is not affected. Counts of proposals and acceptances are returned in
  \code{edge_proposals}: by the way the dyad was drawn (\code{edge},
  \code{uniform}, \code{sbm}), and for the proposals that put an edge on a
  dyad without one (\code{new_edges}).

  The default is \code{FALSE}. Turn it on for a sparse network with many
  groups, where a uniformly random dyad is rarely a plausible edge: on a
  planted network of 600 vertices in 20 groups with 30\% of the edges
  unobserved, 14.8\% of the proposed new edges were accepted against 6.1\%,
  and the gain grows with the number of groups. Turn it on as well for a
  \code{"table"} measurement that forbids a multiplicity between two allowed
  ones when \code{heat_bath = 0}: steps of one edge cannot pass the forbidden
  value, and the geometric steps can. On a dense network, or one with a
  single group, it adds time (about 6\% on a bipartite network of 14,300
  dyads with 96\% of them linked) and changes nothing else.}
  \item{ph, hstep}{Hyperparameter move probability and proposal step size for
  \code{mixed_measured_block_state()}.}
  \item{c, d}{SBM proposal mixing and empty-group creation parameters.}
  \item{init_sbm}{If \code{TRUE} and \code{state} starts from a single-group
  partition, initialize the SBM hierarchy on the initial latent graph before
  MCMC.}
  \item{collect_partitions}{If \code{TRUE}, return sampled SBM partitions in
  \code{partitions}.}
  \item{threshold}{Marginal edge-probability threshold used to construct the
  returned \code{consensus_graph}.}
  \item{max_niter}{Maximum EM iterations for \code{latent_multigraph()}
  (\code{0L} means run until \code{epsilon} convergence).}
}
\description{
Native C++ implementations of Bayesian network reconstruction from noisy or
uncertain measurements (Peixoto 2018) and erased Poisson multigraph inference
(Peixoto 2020), matching graph-tool's \code{MeasuredBlockState},
\code{MixedMeasuredBlockState}, \code{UncertainBlockState},
\code{LatentMultigraphBlockState}, and \code{latent_multigraph()}.
}
\details{
All four reconstruction models combine an exact dynamic-edge flat or nested SBM
prior with a measurement likelihood over observed dyads:
\itemize{
  \item \code{measured_block_state()}: repeated binary observations
  \eqn{(n_{ij}, x_{ij})} with unknown Beta-prior or fixed homogeneous
  false-negative (\eqn{p}) and false-positive (\eqn{q}) rates.
  \item \code{mixed_measured_block_state()}: heterogeneous per-dyad
  Beta-Binomial error rates with joint hyperparameter MCMC over
  \eqn{(\alpha, \beta, \mu, \nu)}.
  \item \code{uncertain_block_state()}: extraneous per-edge probability
  estimates \eqn{q_{ij}} and default non-edge probability \eqn{q_{\mathrm{default}}}.
  \item \code{llr_block_state()}: any measurement model whose likelihood
  factorises over dyads, given as per-dyad log-likelihood ratios.
  \code{set_dyad_llr()} replaces the ratios of an existing state (for
  example between Gibbs updates of the measurement model's parameters),
  keeping its latent network and partition.
  \item \code{latent_multigraph_block_state()}: Bayesian posterior over latent
  edge multiplicities and self-loops conditioned on an erased simple graph.
}
\code{latent_multigraph()} implements the fast \eqn{O(V + E)}
Expectation-Maximization algorithm of Peixoto (2020) for maximum-likelihood
expected edge and self-loop multiplicities.

With \code{type}, \code{latent_multigraph_block_state()} and
\code{latent_multigraph()} treat the graph as bipartite (an rgraphtool
extension). The Bayesian state samples multiplicities on the observed
cross-type edges under the bipartite SBM prior, with no self-loops. The EM
fits \eqn{\lambda_{ij} = \theta_i \theta_j} over cross-type dyads only: there
is no self-loop term, no self-loop rows are returned, and \eqn{\theta} is
normalised within each type.

\code{\link{latent_poisson_block_state}} generalises these states to latent
multiplicities scored by a per-dyad measurement.
}
\value{
Constructors return a \code{rgraphtool_uncertain_block_state}.
\code{uncertain_description_length()} returns a numeric scalar (or breakdown
list). \code{measured_error_posterior()} returns Beta posterior parameters,
means, and standard deviations for \eqn{p} and \eqn{q}.
\code{edge_probabilities()} returns a numeric vector of conditional (log-)
probabilities. \code{reconstruct_network()} returns a
\code{rgraphtool_reconstruction} containing posterior marginal edge
probabilities (\code{edges}), a thresholded \code{consensus_graph}, the final
\code{state}, posterior error-rate traces (\code{p_samples}/\code{q_samples}
for \code{measured_block_state()}; \code{h_samples}, a matrix of sampled
\eqn{(\alpha, \beta, \mu, \nu)}, for \code{mixed_measured_block_state()}),
and entropy history.
\code{latent_multigraph()} returns a \code{rgraphtool_latent_multigraph} with
expected edge and self-loop weights (\code{edges}), vertex propensities
\code{theta_out}/\code{theta_in}, and convergence diagnostics.
}
\references{
Peixoto, T. P. (2018). Reconstructing networks with unknown and heterogeneous
errors. \emph{Physical Review X} 8, 041011. doi:10.1103/PhysRevX.8.041011

Peixoto, T. P. (2020). Latent Poisson models for networks with heterogeneous
density. \emph{Physical Review E} 102, 012309. doi:10.1103/PhysRevE.102.012309
}
\seealso{\code{\link{predict_edges}}, \code{\link{evaluate_edge_prediction}},
\code{\link{latent_closure_block_state}},
\code{demo("uncertain_reconstruction")}}
\examples{
g <- graph_create(8, directed = FALSE)
e <- rbind(t(combn(1:4, 2)), t(combn(5:8, 2)), c(4, 5))
graph_add_edges(g, e, properties = list(n = rep(3, nrow(e)), x = rep(3, nrow(e))))
st <- measured_block_state(g, n = "n", x = "x", n_default = 3L, x_default = 0L)
uncertain_description_length(st)
em <- latent_multigraph(g)
head(em$edges)
}
