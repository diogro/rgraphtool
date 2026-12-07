# Prior for the number of edges of a latent graph (graph-tool 4.2's
# edge_count_dl, plus a beta-binomial).

.edge_count_kinds <- c("none", "uniform", "zipf", "log-star", "poisson",
                       "geometric", "beta-binomial")

# The (kind, aE, a, b) vector passed to C++, or NULL for the state's default.
.edge_count_vec <- function(prior) {
  if (is.null(prior)) return(NULL)
  c(match(prior$kind, .edge_count_kinds) - 1L, prior$aE, prior$connectance)
}

#' @noRd
#' @export
set_edge_count_prior <- function(state, edge_count_dl = "none", aE = 1,
                                 connectance = c(1, 1)) {
  is_unc <- inherits(state, "rgraphtool_uncertain_block_state")
  is_dyn <- inherits(state, "rgraphtool_dynamics_block_state")
  if (!is_unc && !is_dyn) {
    stop("state must be a reconstruction state (measured, mixed, uncertain, ",
         "LLR, latent multigraph, latent Poisson or dynamics)", call. = FALSE)
  }
  if (is.null(edge_count_dl)) {
    # back to the default of the state
    state$edge_count_prior <- NULL
    if (is_dyn) state$default_prior$edge_count <- NULL
    return(state)
  }
  kind <- match.arg(edge_count_dl, .edge_count_kinds)
  aE <- as.numeric(aE)
  if (length(aE) != 1L || is.na(aE) || !is.finite(aE) || aE <= 0) {
    stop("aE must be a positive number", call. = FALSE)
  }
  connectance <- as.numeric(connectance)
  if (length(connectance) != 2L || anyNA(connectance) ||
      any(!is.finite(connectance)) || any(connectance <= 0)) {
    stop("connectance must be the two positive shapes of a Beta distribution",
         call. = FALSE)
  }
  prior <- list(kind = kind, aE = aE, connectance = connectance)
  state$edge_count_prior <- prior
  if (is_dyn) state$default_prior$edge_count <- .edge_count_vec(prior)
  state
}
