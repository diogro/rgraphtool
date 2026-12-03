\name{latent_poisson_block_state}
\alias{latent_poisson_block_state}
\alias{dyad_measurement}
\alias{set_dyad_measurement}
\alias{edge_multiplicity_probabilities}
\alias{multiplicity_marginals}
\alias{print.rgraphtool_dyad_measurement}
\title{Weighted latent networks: latent Poisson multigraphs with a measurement}
\usage{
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

\method{print}{rgraphtool_dyad_measurement}(x, ...)
}
\arguments{
  \item{family}{The measurement family (see Details).}
  \item{dyads}{A two-column matrix or data frame of 1-based vertex pairs: the
  dyads that carry data. Each dyad is listed once, except in the count
  families (\code{"poisson"}, \code{"detection"}, \code{"negbin"}), where
  each row is one sampling occasion and a dyad has one row per occasion.}
  \item{llr}{For \code{"binary"}: one log-likelihood ratio
  \eqn{\ln P(\mathrm{data} \mid w_{ij} > 0) - \ln P(\mathrm{data} \mid w_{ij} = 0)}
  per row of \code{dyads}. \code{Inf} forces an edge and \code{-Inf} forbids
  one.}
  \item{table}{For \code{"table"}: a list with one numeric vector per row of
  \code{dyads}, holding \eqn{\ell_{ij}(0), \ell_{ij}(1), \dots}, or a matrix
  with one row per dyad. Values are finite or \code{-Inf}. A dyad cannot
  exceed the last multiplicity of its vector.}
  \item{count}{For \code{"poisson"} and \code{"negbin"}: the number of
  events recorded on each row, a whole number. \code{"detection"} takes
  \code{count > 0} when \code{detected} is not given.}
  \item{detected}{For \code{"detection"}: whether the dyad was recorded on
  each row.}
  \item{exposure}{For the count families: the non-negative exposure
  \eqn{\varepsilon} of each row, 1 by default. A row with zero exposure
  cannot hold a count.}
  \item{occasion}{Optional occasion labels for the count families, used only
  to check that no dyad has two rows for the same occasion.}
  \item{shape}{For \code{"negbin"}: the negative binomial shape
  \eqn{\phi > 0}.}
  \item{fp_rate}{For the count families: what a dyad with \eqn{w = 0}
  produces. A false-positive rate \eqn{q \ge 0} per unit exposure for
  \code{"poisson"} and \code{"negbin"}, and a false-positive probability
  \eqn{0 \le q < 1} per occasion for \code{"detection"}. The default 0 means
  that a dyad with any record is an edge.}
  \item{default}{What dyads not listed in \code{dyads} get. \code{"binary"}:
  a log-likelihood ratio, \code{-Inf} by default (never an edge), as in
  \code{\link{llr_block_state}}. \code{"table"}: a vector
  \eqn{\ell(0), \ell(1), \dots} with a finite first value, or \code{NULL} for
  no data, i.e. \eqn{\ell \equiv 0} at every multiplicity. Not used by
  \code{"erased"} or the count families.}
  \item{default_exposure}{For the count families: the exposures of the
  occasions on which every unlisted dyad was looked for and not recorded,
  one value per occasion. \code{NULL} (the default) means unlisted dyads
  carry no data.}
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
  For the count families the default is one edge of multiplicity 1 on each
  dyad with a record. The start must be possible under the measurement.}
  \item{self_loops}{Whether self-loops are valid dyads.}
  \item{state}{A state from \code{latent_poisson_block_state()}.}
  \item{...}{For \code{set_dyad_measurement()}: named arguments of
  \code{dyad_measurement()} to replace, any except \code{family},
  \code{dyads} and \code{occasion}. Ignored by \code{print()}.}
  \item{edges}{A two-column matrix or data frame of 1-based vertex pairs to
  query.}
  \item{w_max}{The largest multiplicity to report.}
  \item{log}{Whether to return log-probabilities.}
  \item{epsilon}{The normalising sum over multiplicities above \code{w_max}
  stops when a term adds less than this relative amount.}
  \item{x}{A measurement for \code{print()}. For
  \code{multiplicity_marginals()}, the result of
  \code{\link{reconstruct_network}} on a latent Poisson state.}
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
  \item{\code{"poisson"}}{Counts \eqn{n_{ijt}} on occasions \eqn{t} with
  exposure \eqn{\varepsilon_{ijt}}. Given \eqn{w_{ij} > 0} the count is
  Poisson with mean \eqn{w_{ij} \varepsilon_{ijt}}, and given
  \eqn{w_{ij} = 0} it is Poisson with mean \eqn{q \varepsilon_{ijt}}. The
  multiplicity is the rate per unit exposure.}
  \item{\code{"negbin"}}{As \code{"poisson"}, but given \eqn{w_{ij} > 0}
  the count is negative binomial with mean \eqn{w_{ij} \varepsilon_{ijt}}
  and shape \eqn{\phi}, i.e. variance \eqn{\mu + \mu^2 / \phi}. A dyad
  with \eqn{w_{ij} = 0} stays Poisson with mean \eqn{q \varepsilon_{ijt}}.}
  \item{\code{"detection"}}{Presence or absence on each occasion. Given
  \eqn{w_{ij} > 0} the dyad is recorded with probability
  \eqn{1 - \exp(-w_{ij} \varepsilon_{ijt})}, and given \eqn{w_{ij} = 0}
  with probability \eqn{q}.}
}
The count families add the terms that do not depend on the multiplicities
to \code{log_lik_const} themselves, so that the measurement entropy is the
full negative log-likelihood of the records.

\code{\link{reconstruct_network}} mixes two kinds of edge step for this
state. A fraction \code{heat_bath} (default 0.5) are heat-bath updates,
which pick a dyad and draw its multiplicity from the exact conditional
distribution given the partition and every other multiplicity, so that a
multiplicity in the hundreds is reached in one step. The rest change one
multiplicity by one. The conditional is summed over
\eqn{w = 0, 1, \dots} until a decreasing term adds less than
\code{epsilon} of the total, which cuts an upper tail of about that mass.

\code{set_dyad_measurement()} replaces parameters or data of the
measurement (e.g. \code{shape}, \code{fp_rate} or \code{exposure}) and keeps
the latent network and the partition. An outer loop can therefore alternate
\code{\link{reconstruct_network}} with updates of the measurement
parameters. The replacement is refused when the current latent network is
impossible under it.

\code{edge_multiplicity_probabilities()} gives the exact conditional
distribution of \eqn{w_{ij}} for each queried dyad, given the partition and
every other multiplicity of the state. Its first column equals one minus
\code{\link{edge_probabilities}}. \code{multiplicity_marginals()} gives the
posterior marginals collected by \code{\link{reconstruct_network}}, with one
row per listed dyad followed by any other dyad that held an edge in a sample.

The state works with \code{\link{uncertain_description_length}},
\code{\link{edge_probabilities}} (the exact conditional probability that
\eqn{w_{ij} > 0}) and \code{\link{reconstruct_network}}, whose
\code{mean_weight} and \code{sd_weight} columns are the posterior mean and
standard deviation of the multiplicity.
}
\value{
\code{dyad_measurement()} returns a \code{rgraphtool_dyad_measurement}.
\code{latent_poisson_block_state()} returns a
\code{rgraphtool_uncertain_block_state}, and so does
\code{set_dyad_measurement()}.
\code{edge_multiplicity_probabilities()} returns a matrix with one row per
queried dyad and columns \code{w0}, \dots, \code{w<w_max>}. Rows sum to
less than one when multiplicities above \code{w_max} have mass.
\code{multiplicity_marginals()} returns a data frame with columns
\code{from}, \code{to}, \code{p_edge} (the posterior probability that
\eqn{w > 0}), \code{mean_w} and \code{sd_w}.
}
\seealso{\code{\link{llr_block_state}},
\code{\link{latent_multigraph_block_state}},
\code{\link{reconstruct_network}},
\code{demo("weighted_reconstruction")}}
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

# the same counts through the poisson family, with false positives at rate
# 0.01 and the shape of a negative binomial replaced along the way
m <- dyad_measurement("poisson", dy, count = n, exposure = rep(1.5, 4),
                      fp_rate = 0.01)
st <- latent_poisson_block_state(g, m, type = "type")
rec <- reconstruct_network(st, nsamples = 200, burnin = 100)
multiplicity_marginals(rec)
edge_multiplicity_probabilities(rec$state, dy, w_max = 5)
m <- dyad_measurement("negbin", dy, count = n, exposure = rep(1.5, 4),
                      shape = 2, fp_rate = 0.01)
st <- latent_poisson_block_state(g, m, type = "type")
st <- set_dyad_measurement(st, shape = 0.5)
uncertain_description_length(st)
}
