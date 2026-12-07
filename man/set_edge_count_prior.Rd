\name{set_edge_count_prior}
\alias{set_edge_count_prior}
\title{Prior for the number of edges of a latent network}
\usage{
set_edge_count_prior(state, edge_count_dl = "none", aE = 1,
  connectance = c(1, 1))
}
\arguments{
  \item{state}{A reconstruction state: one made by
    \code{\link{measured_block_state}()},
    \code{\link{mixed_measured_block_state}()},
    \code{\link{uncertain_block_state}()}, \code{\link{llr_block_state}()},
    \code{\link{latent_multigraph_block_state}()},
    \code{\link{latent_poisson_block_state}()} or one of the dynamics block
    states (for example \code{\link{pseudo_ising_block_state}()}).}
  \item{edge_count_dl}{The prior, one of \code{"none"}, \code{"uniform"},
    \code{"zipf"}, \code{"log-star"}, \code{"poisson"}, \code{"geometric"} and
    \code{"beta-binomial"} (see Details). \code{NULL} restores the default of
    the state.}
  \item{aE}{Mean number of edges of the \code{"poisson"} prior.}
  \item{connectance}{The two shapes \code{c(a, b)} of the Beta prior of the
    connectance, for \code{"beta-binomial"}. The prior mean of the connectance
    is \code{a / (a + b)}.}
}
\value{
  The state with the prior stored. Description lengths, edge probabilities
  and the samplers (\code{\link{reconstruct_network}()},
  \code{\link{reconstruct_dynamics}()}) that are given this state use the
  prior.
}
\description{
  Chooses the prior \eqn{P(E)} for the number of edges \eqn{E} of the latent
  network of a reconstruction state. Its negative logarithm is added to the
  description length.
}
\details{
  The block model takes the number of edges as given. This does not matter
  for an observed network, where \eqn{E} is fixed, but the edges of a latent
  network change during sampling. Without a prior (\code{"none"}), every
  number of edges is equally likely beforehand, which is not a proper
  distribution for multigraphs.

  The states made by the uncertain-network constructors have no prior by
  default, and the dynamics states use \code{"geometric"}. Both are the
  defaults of graph-tool 3.9. graph-tool 4.2 uses \code{"uniform"} for simple
  graphs and \code{"zipf"} for multigraphs by default.

  With \eqn{T} the number of vertex pairs that can hold an edge, the priors
  are:
  \describe{
    \item{\code{"uniform"}}{\eqn{P(E) = 1 / (T + 1)} for \eqn{E \le T}{E <= T}.
      It adds a constant to the description length and does not change the
      sampling. For simple graphs.}
    \item{\code{"zipf"}}{\eqn{P(E) = 1 / ((E + 1)(E + 2))}. One more edge
      costs about \eqn{2 / E}.}
    \item{\code{"log-star"}}{Rissanen's universal code for the integer
      \eqn{E + 1}.}
    \item{\code{"poisson"}}{A Poisson distribution with mean \code{aE}.}
    \item{\code{"geometric"}}{\eqn{P(E) = (T / (T + 1))^E / (T + 1)}{P(E) =
      (T / (T + 1))^E / (T + 1)}.}
    \item{\code{"beta-binomial"}}{The connectance \eqn{E / T} has a
      Beta(\code{a}, \code{b}) prior, integrated out. With \code{c(1, 1)} it
      equals \code{"uniform"}. For simple graphs: more than \eqn{T} edges
      have probability zero.}
  }
  The first five are the options of graph-tool 4.2's entropy argument
  \code{edge_count_dl}, and \code{"beta-binomial"} is an addition. For a
  bipartite state \eqn{T} counts the pairs of vertices of different types,
  where graph-tool counts all pairs. For multigraphs \eqn{E} is the sum of
  the edge multiplicities.

  \code{density = TRUE} in \code{\link{uncertain_description_length}()} and
  \code{\link{dynamics_description_length}()} is the older way to ask for the
  Poisson prior for one evaluation, and takes precedence over the stored
  prior.
}
\examples{
g <- graph_create(6L, directed = FALSE)
graph_add_edges(g, rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6)))
st <- uncertain_block_state(g, q = rep(0.9, 5), q_default = 0.05, nested = FALSE)
uncertain_description_length(st)

st_z <- set_edge_count_prior(st, "zipf")
# five edges: the prior adds log(6) + log(7)
uncertain_description_length(st_z) - uncertain_description_length(st)

# a wide prior for the connectance, centred at 20 percent
st_c <- set_edge_count_prior(st, "beta-binomial", connectance = c(1, 4))
}
