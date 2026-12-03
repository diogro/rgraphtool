\name{latent_poisson_block_state}
\alias{latent_poisson_block_state}
\alias{dyad_measurement}
\alias{print.rgraphtool_dyad_measurement}
\title{Weighted latent networks: latent Poisson multigraphs with a measurement}
\usage{
dyad_measurement(family = c("erased", "binary", "table"), dyads,
  llr = NULL, table = NULL, default = NULL, log_lik_const = 0)

latent_poisson_block_state(graph, measurement, nested = TRUE, blocks = NULL,
  latent_edges = NULL, latent_weights = NULL,
  degree_corrected = TRUE,
  degree_prior = c("distributed", "uniform"),
  self_loops = FALSE, q_max = Inf, type = NULL)

\method{print}{rgraphtool_dyad_measurement}(x, ...)
}
\arguments{
  \item{family}{The measurement family (see Details).}
  \item{dyads}{A two-column matrix or data frame of 1-based vertex pairs: the
  dyads that carry data. Each dyad may be listed once.}
  \item{llr}{For \code{"binary"}: one log-likelihood ratio
  \eqn{\ln P(\mathrm{data} \mid w_{ij} > 0) - \ln P(\mathrm{data} \mid w_{ij} = 0)}
  per row of \code{dyads}. \code{Inf} forces an edge and \code{-Inf} forbids
  one.}
  \item{table}{For \code{"table"}: a list with one numeric vector per row of
  \code{dyads}, holding \eqn{\ell_{ij}(0), \ell_{ij}(1), \dots}, or a matrix
  with one row per dyad. Values are finite or \code{-Inf}. A dyad cannot
  exceed the last multiplicity of its vector.}
  \item{default}{What dyads not listed in \code{dyads} get. \code{"binary"}:
  a log-likelihood ratio, \code{-Inf} by default (never an edge), as in
  \code{\link{llr_block_state}}. \code{"table"}: a vector
  \eqn{\ell(0), \ell(1), \dots} with a finite first value, or \code{NULL} for
  no data, i.e. \eqn{\ell \equiv 0} at every multiplicity. Not used by
  \code{"erased"}.}
  \item{log_lik_const}{Terms of the log-likelihood that do not depend on the
  multiplicities, added so that \code{uncertain_description_length()} is the
  full negative log-likelihood. It does not affect sampling.}
  \item{graph}{A graph created by \code{\link{graph_create}}. Its edges set
  the starting latent network unless \code{latent_edges} is given.}
  \item{measurement}{A measurement from \code{dyad_measurement()}.}
  \item{nested, blocks, degree_corrected, degree_prior, q_max, type}{As in
  \code{\link{llr_block_state}}.}
  \item{latent_edges, latent_weights}{The starting latent multigraph: a
  two-column matrix and integer multiplicities (default 1). By default the
  listed dyads for \code{"erased"} and the edges of \code{graph} otherwise.
  The start must be possible under the measurement.}
  \item{self_loops}{Whether self-loops are valid dyads.}
  \item{x}{A measurement.}
  \item{...}{Ignored.}
}
\description{
A latent multigraph with integer multiplicities \eqn{w_{ij} \ge 0} under the
exact multigraph SBM prior (flat or nested, optionally bipartite), observed
through a per-dyad log-likelihood \eqn{\ell_{ij}(w_{ij})} of the data given
the multiplicity. Unlike \code{\link{llr_block_state}} and the measured
states, which see only whether \eqn{w_{ij} > 0}, every change of multiplicity
is scored, so the posterior carries edge weights as well as edges.

This state is an rgraphtool extension with no counterpart in graph-tool 3.9.
}
\details{
The measurement entropy is
\eqn{-[\mathrm{log\_lik\_const} + \sum_{ij} \ell_{ij}(w_{ij})]}, summed over
every dyad, and a move \eqn{w_{ij} \to w'_{ij}} changes it by
\eqn{-[\ell_{ij}(w'_{ij}) - \ell_{ij}(w_{ij})]}. Families:
\describe{
  \item{\code{"erased"}}{Deterministic erasure. A listed dyad is an observed
  edge and has \eqn{w > 0}; an unlisted dyad has \eqn{w = 0}; unobserved
  self-loops are free when \code{self_loops = TRUE}. This reproduces
  \code{\link{latent_multigraph_block_state}}.}
  \item{\code{"binary"}}{\eqn{\ell(w) = r_{ij}} for \eqn{w > 0} and
  \eqn{\ell(0) = 0}, with \eqn{r_{ij}} the dyad's log-likelihood ratio. This
  reproduces \code{\link{llr_block_state}}.}
  \item{\code{"table"}}{\eqn{\ell_{ij}(w)} given directly for
  \eqn{w = 0, \dots, W_{ij}}, and \eqn{-\infty} above \eqn{W_{ij}}. Any
  measurement model that factorises over dyads can be passed this way.}
}
The state works with \code{\link{uncertain_description_length}},
\code{\link{edge_probabilities}} (the exact conditional probability that
\eqn{w_{ij} > 0}) and \code{\link{reconstruct_network}}, whose
\code{mean_weight} column is the posterior mean multiplicity.
}
\value{
\code{dyad_measurement()} returns a \code{rgraphtool_dyad_measurement}.
\code{latent_poisson_block_state()} returns a
\code{rgraphtool_uncertain_block_state}.
}
\seealso{\code{\link{llr_block_state}},
\code{\link{latent_multigraph_block_state}},
\code{\link{reconstruct_network}}}
\examples{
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
}
