# Uncertain network reconstruction, measured networks, extraneous edge
# probabilities, latent Poisson multigraphs, and Bayesian edge prediction.
#
# Copyright (C) 2006-2026 Tiago de Paula Peixoto (graph-tool algorithms)
# Copyright (C) 2026 Diogo Melo (R port)
# LGPL-3+

.MODEL_MEASURED <- 0L
.MODEL_MIXED <- 1L
.MODEL_UNCERTAIN <- 2L
.MODEL_LATENT_MULTI <- 3L
.MODEL_LLR <- 4L
.MODEL_LATENT_POISSON <- 5L

.uncertain_resolve_edge_vec <- function(graph, val, default_val, name) {
  m <- graph_num_edges(graph)
  if (is.null(val)) {
    return(rep(default_val, m))
  }
  if (is.character(val) && length(val) == 1L) {
    v <- graph_edge_property(graph, val)
    return(as.numeric(v))
  }
  if (!is.numeric(val) || length(val) != m || anyNA(val)) {
    stop(sprintf("%s must be NULL, an edge property name, or a numeric vector of length %d",
                 name, m), call. = FALSE)
  }
  as.numeric(val)
}

.uncertain_validate_bs <- function(N, blocks, nested) {
  if (is.null(blocks)) {
    if (nested) return(list(rep(1L, N), 1L))
    return(list(rep(1L, N)))
  }
  if (inherits(blocks, "rgraphtool_nested_block_state")) {
    bs <- lapply(blocks$levels, function(x) as.integer(x))
    if (!nested) return(list(bs[[1L]]))
    return(bs)
  }
  if (inherits(blocks, "rgraphtool_block_state")) {
    b0 <- as.integer(blocks$blocks)
    if (nested) return(list(b0, rep(1L, max(1L, max(b0)))))
    return(list(b0))
  }
  if (is.list(blocks)) {
    bs <- lapply(blocks, function(x) {
      if (!is.numeric(x) || anyNA(x) || any(x < 1)) {
        stop("Each element of blocks must be a valid 1-based integer vector", call. = FALSE)
      }
      as.integer(x)
    })
    if (length(bs) == 0L || length(bs[[1L]]) != N) {
      stop(sprintf("blocks[[1]] must have length N (%d)", N), call. = FALSE)
    }
    if (!nested && length(bs) > 1L) bs <- bs[1L]
    if (nested && length(bs) == 1L) {
      bs[[2L]] <- rep(1L, max(1L, max(bs[[1L]])))
    }
    return(bs)
  }
  if (is.numeric(blocks) && length(blocks) == N && !anyNA(blocks) && all(blocks >= 1)) {
    b0 <- as.integer(blocks)
    if (nested) return(list(b0, rep(1L, max(1L, max(b0)))))
    return(list(b0))
  }
  stop("blocks must be NULL, a length-N integer vector, a hierarchy list, or a block state",
       call. = FALSE)
}

.uncertain_validate_edges_mat <- function(edges, N, name = "edges") {
  if (is.data.frame(edges)) {
    if (ncol(edges) < 2L) stop(sprintf("%s must have at least 2 columns", name), call. = FALSE)
    edges <- as.matrix(edges[, 1:2, drop = FALSE])
  }
  if (!is.matrix(edges) || ncol(edges) != 2L || !is.numeric(edges)) {
    stop(sprintf("%s must be a two-column numeric matrix or data.frame", name), call. = FALSE)
  }
  if (nrow(edges) > 0L && (anyNA(edges) || any(edges < 1) || any(edges > N) ||
                           any(edges != floor(edges)))) {
    stop(sprintf("%s must contain valid 1-based vertex IDs in 1..%d", name, N), call. = FALSE)
  }
  storage.mode(edges) <- "integer"
  edges
}

# Bipartite type for uncertain states: NULL (no constraint), a vertex property
# name, or a length-N logical/0-1/two-level vector. Returns 0/1 integers.
.uncertain_resolve_type <- function(graph, type, self_loops) {
  if (is.null(type)) return(NULL)
  if (is.character(type) && length(type) == 1L &&
      type %in% graph_vertex_properties(graph)) {
    type <- graph_vertex_property(graph, type)
  }
  t_int <- validate_bipartite_type(graph, type)
  if (length(unique(t_int)) != 2L) {
    stop("a bipartite uncertain state needs vertices of both types", call. = FALSE)
  }
  if (isTRUE(self_loops)) {
    stop("self_loops must be FALSE for a bipartite uncertain state", call. = FALSE)
  }
  check_bipartite_edges(graph, t_int)
  t_int
}

# Type-pure starting hierarchy for a bipartite uncertain state. A single level
# (or NULL, meaning one group per type) gets a top level with one group per
# type when nested; every level is checked for groups that mix types.
.uncertain_typed_bs <- function(blocks, vtype, nested) {
  levels <- if (is.null(blocks)) {
    list(vtype + 1L)
  } else if (inherits(blocks, "rgraphtool_nested_bipartite_block_state") ||
             inherits(blocks, "rgraphtool_nested_block_state")) {
    blocks$levels
  } else if (inherits(blocks, "rgraphtool_bipartite_block_state") ||
             inherits(blocks, "rgraphtool_block_state")) {
    list(blocks$blocks)
  } else if (is.list(blocks)) {
    blocks
  } else {
    list(blocks)
  }
  levels <- lapply(levels, function(x) {
    if (!is.numeric(x) || anyNA(x) || any(x < 1)) {
      stop("Each element of blocks must be a valid 1-based integer vector", call. = FALSE)
    }
    as.integer(x)
  })
  if (length(levels[[1L]]) != length(vtype)) {
    stop(sprintf("blocks[[1]] must have length N (%d)", length(vtype)), call. = FALSE)
  }
  if (!isTRUE(nested)) levels <- levels[1L]
  # node ids at the current level and their types (indexed by node id)
  nodes <- seq_along(vtype)
  ntype <- vtype
  for (l in seq_along(levels)) {
    if (length(levels[[l]]) < max(nodes)) {
      stop(sprintf("blocks[[%d]] has fewer entries than nodes at that level", l),
           call. = FALSE)
    }
    b <- levels[[l]][nodes]
    t <- ntype[nodes]
    mixed <- tapply(t, b, function(x) length(unique(x)) > 1L)
    if (any(mixed)) {
      stop(sprintf("blocks[[%d]] puts nodes of different bipartite types in the same group", l),
           call. = FALSE)
    }
    groups <- sort(unique(b))
    gtype <- integer(max(groups))
    gtype[b] <- t
    nodes <- groups
    ntype <- gtype
  }
  if (isTRUE(nested) && length(levels) == 1L) {
    top <- rep(1L, max(nodes))
    top[nodes] <- ntype[nodes] + 1L
    levels[[2L]] <- top
  }
  levels
}

.uncertain_build_state <- function(model_code, model_name, graph, obs_edges,
                                   obs_v1, obs_v2, def1, def2, hparams,
                                   lp, lq, nested, blocks, latent_edges,
                                   latent_weights, degree_corrected, degree_prior,
                                   self_loops, q_max, vtype = NULL) {
  graph_pointer(graph)
  N <- graph_num_vertices(graph)
  directed <- isTRUE(graph$directed)
  degree_prior <- match.arg(degree_prior, c("distributed", "uniform"))
  dist_flag <- identical(degree_prior, "distributed")
  nested <- isTRUE(nested)
  degree_corrected <- isTRUE(degree_corrected)
  self_loops <- isTRUE(self_loops)

  bs <- if (is.null(vtype)) {
    .uncertain_validate_bs(N, blocks, nested)
  } else {
    .uncertain_typed_bs(blocks, vtype, nested)
  }

  if (is.null(latent_edges)) {
    lat_e <- obs_edges
    lat_w <- if (is.null(latent_weights)) rep(1L, nrow(lat_e)) else as.integer(latent_weights)
  } else {
    lat_e <- .uncertain_validate_edges_mat(latent_edges, N, "latent_edges")
    lat_w <- if (is.null(latent_weights)) rep(1L, nrow(lat_e)) else as.integer(latent_weights)
  }
  if (length(lat_w) != nrow(lat_e) || anyNA(lat_w) || any(lat_w < 0L)) {
    stop("latent_weights must be a non-negative integer vector matching latent_edges", call. = FALSE)
  }
  keep <- lat_w > 0L
  lat_e <- lat_e[keep, , drop = FALSE]
  lat_w <- lat_w[keep]
  if (!is.null(vtype) && nrow(lat_e) > 0L &&
      any(vtype[lat_e[, 1L]] == vtype[lat_e[, 2L]])) {
    stop("latent_edges must join vertices of different bipartite types", call. = FALSE)
  }

  structure(
    list(
      model_code = as.integer(model_code),
      model = model_name,
      graph = graph,
      n_vertices = as.integer(N),
      directed = directed,
      self_loops = self_loops,
      nested = nested,
      degree_corrected = degree_corrected,
      degree_prior = degree_prior,
      dist = dist_flag,
      q_max = as.numeric(q_max),
      obs_edges = obs_edges,
      obs_v1 = as.numeric(obs_v1),
      obs_v2 = as.numeric(obs_v2),
      def1 = as.numeric(def1),
      def2 = as.numeric(def2),
      hparams = as.numeric(hparams),
      lp = as.numeric(lp),
      lq = as.numeric(lq),
      latent_edges = lat_e,
      latent_weights = as.integer(lat_w),
      bs = bs,
      vtype = if (is.null(vtype)) integer(0) else as.integer(vtype)
    ),
    class = "rgraphtool_uncertain_block_state"
  )
}

#' @noRd
#' @export
measured_block_state <- function(graph, n = NULL, x = NULL,
                                 n_default = 1L, x_default = 0L,
                                 fn_params = list(alpha = 1, beta = 1),
                                 fp_params = list(mu = 1, nu = 1),
                                 lp = NA_real_, lq = NA_real_,
                                 nested = TRUE, blocks = NULL,
                                 latent_edges = NULL, latent_weights = NULL,
                                 degree_corrected = TRUE,
                                 degree_prior = c("distributed", "uniform"),
                                 self_loops = FALSE, q_max = Inf, type = NULL) {
  graph_pointer(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  obs_edges <- graph_edges(graph)
  nv <- .uncertain_resolve_edge_vec(graph, n, 1, "n")
  xv <- .uncertain_resolve_edge_vec(graph, x, 1, "x")
  if (any(nv < 0) || any(xv < 0) || any(xv > nv)) {
    stop("Measured counts must satisfy 0 <= x <= n", call. = FALSE)
  }
  if (n_default < 0 || x_default < 0 || x_default > n_default) {
    stop("Default counts must satisfy 0 <= x_default <= n_default", call. = FALSE)
  }
  alpha <- if (!is.null(fn_params$alpha)) fn_params$alpha else 1
  beta  <- if (!is.null(fn_params$beta))  fn_params$beta  else 1
  mu    <- if (!is.null(fp_params$mu))    fp_params$mu    else 1
  nu    <- if (!is.null(fp_params$nu))    fp_params$nu    else 1
  hparams <- c(alpha, beta, mu, nu)
  if (any(!is.finite(hparams)) || any(hparams <= 0)) {
    stop("Beta hyperparameters (alpha, beta, mu, nu) must be positive finite numbers", call. = FALSE)
  }
  if (!is.na(lp) && (!is.finite(lp) || lp > 0)) {
    stop("lp must be NA or a non-positive log-probability (<= 0)", call. = FALSE)
  }
  if (!is.na(lq) && (!is.finite(lq) || lq > 0)) {
    stop("lq must be NA or a non-positive log-probability (<= 0)", call. = FALSE)
  }
  .uncertain_build_state(
    .MODEL_MEASURED, "measured", graph, obs_edges, nv, xv,
    n_default, x_default, hparams,
    if (is.na(lp)) NaN else lp, if (is.na(lq)) NaN else lq,
    nested, blocks, latent_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
}

#' @noRd
#' @export
mixed_measured_block_state <- function(graph, n = NULL, x = NULL,
                                       n_default = 1L, x_default = 0L,
                                       fn_params = list(alpha = 1, beta = 1),
                                       fp_params = list(mu = 1, nu = 1),
                                       lq = NA_real_,
                                       nested = TRUE, blocks = NULL,
                                       latent_edges = NULL, latent_weights = NULL,
                                       degree_corrected = TRUE,
                                       degree_prior = c("distributed", "uniform"),
                                       self_loops = FALSE, q_max = Inf, type = NULL) {
  graph_pointer(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  obs_edges <- graph_edges(graph)
  nv <- .uncertain_resolve_edge_vec(graph, n, 1, "n")
  xv <- .uncertain_resolve_edge_vec(graph, x, 1, "x")
  if (any(nv < 0) || any(xv < 0) || any(xv > nv)) {
    stop("Measured counts must satisfy 0 <= x <= n", call. = FALSE)
  }
  if (n_default < 0 || x_default < 0 || x_default > n_default) {
    stop("Default counts must satisfy 0 <= x_default <= n_default", call. = FALSE)
  }
  alpha <- if (!is.null(fn_params$alpha)) fn_params$alpha else 1
  beta  <- if (!is.null(fn_params$beta))  fn_params$beta  else 1
  mu    <- if (!is.null(fp_params$mu))    fp_params$mu    else 1
  nu    <- if (!is.null(fp_params$nu))    fp_params$nu    else 1
  hparams <- c(alpha, beta, mu, nu)
  if (any(!is.finite(hparams)) || any(hparams <= 0)) {
    stop("Beta hyperparameters (alpha, beta, mu, nu) must be positive finite numbers", call. = FALSE)
  }
  if (!is.na(lq) && (!is.finite(lq) || lq > 0)) {
    stop("lq must be NA or a non-positive log-probability (<= 0)", call. = FALSE)
  }
  .uncertain_build_state(
    .MODEL_MIXED, "mixed_measured", graph, obs_edges, nv, xv,
    n_default, x_default, hparams, NaN, if (is.na(lq)) NaN else lq,
    nested, blocks, latent_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
}

#' @noRd
#' @export
uncertain_block_state <- function(graph, q = NULL, q_default = 0,
                                  nested = TRUE, blocks = NULL,
                                  latent_edges = NULL, latent_weights = NULL,
                                  degree_corrected = TRUE,
                                  degree_prior = c("distributed", "uniform"),
                                  self_loops = FALSE, q_max = Inf, type = NULL) {
  graph_pointer(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  obs_edges <- graph_edges(graph)
  qv <- .uncertain_resolve_edge_vec(graph, q, 0.5, "q")
  if (any(qv < 0) || any(qv > 1)) {
    stop("Edge probabilities q must lie in [0, 1]", call. = FALSE)
  }
  if (!is.numeric(q_default) || length(q_default) != 1L || is.na(q_default) ||
      q_default < 0 || q_default > 1) {
    stop("q_default must be a single numeric value in [0, 1]", call. = FALSE)
  }
  .uncertain_build_state(
    .MODEL_UNCERTAIN, "uncertain", graph, obs_edges, qv, numeric(length(qv)),
    q_default, 0, c(1, 1, 1, 1), NaN, NaN,
    nested, blocks, latent_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
}

#' @noRd
#' @export
llr_block_state <- function(graph, dyads, llr, llr_default = -Inf,
                            log_lik_const = 0,
                            nested = TRUE, blocks = NULL,
                            latent_edges = NULL, latent_weights = NULL,
                            degree_corrected = TRUE,
                            degree_prior = c("distributed", "uniform"),
                            self_loops = FALSE, q_max = Inf, type = NULL) {
  graph_pointer(graph)
  N <- graph_num_vertices(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  dyads <- .uncertain_validate_edges_mat(dyads, N, "dyads")
  if (!is.numeric(llr) || length(llr) != nrow(dyads) || anyNA(llr)) {
    stop("llr must be a numeric vector with one value per row of dyads", call. = FALSE)
  }
  if (!is.numeric(llr_default) || length(llr_default) != 1L || is.na(llr_default)) {
    stop("llr_default must be a single number (-Inf: unlisted dyads are never edges)",
         call. = FALSE)
  }
  if (!is.numeric(log_lik_const) || length(log_lik_const) != 1L ||
      !is.finite(log_lik_const)) {
    stop("log_lik_const must be a single finite number", call. = FALSE)
  }
  if (!is.null(vtype) && nrow(dyads) > 0L &&
      any(vtype[dyads[, 1L]] == vtype[dyads[, 2L]])) {
    stop("dyads must join vertices of different bipartite types", call. = FALSE)
  }
  # the graph's edges are the starting latent network, not the dyad list
  if (is.null(latent_edges)) latent_edges <- graph_edges(graph)
  st <- .uncertain_build_state(
    .MODEL_LLR, "llr", graph, dyads, as.numeric(llr), numeric(length(llr)),
    llr_default, log_lik_const, c(1, 1, 1, 1), NaN, NaN,
    nested, blocks, latent_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
  .llr_check_latent(st)
  st
}

#' @noRd
#' @export
set_dyad_llr <- function(state, llr, llr_default = state$def1) {
  .check_uncertain_state(state)
  if (!identical(state$model, "llr")) {
    stop("set_dyad_llr() requires a state from llr_block_state()", call. = FALSE)
  }
  if (!is.numeric(llr) || length(llr) != length(state$obs_v1) || anyNA(llr)) {
    stop("llr must have one value per dyad of the state", call. = FALSE)
  }
  state$obs_v1 <- as.numeric(llr)
  state$def1 <- as.numeric(llr_default)
  .llr_check_latent(state)
  state
}

# Latent edges must be possible under the current log-likelihood ratios.
.llr_check_latent <- function(state) {
  le <- state$latent_edges
  if (!nrow(le)) return(invisible(TRUE))
  kd <- paste(pmin(state$obs_edges[, 1L], state$obs_edges[, 2L]),
              pmax(state$obs_edges[, 1L], state$obs_edges[, 2L]))
  kl <- paste(pmin(le[, 1L], le[, 2L]), pmax(le[, 1L], le[, 2L]))
  l <- state$obs_v1[match(kl, kd)]
  l[is.na(l)] <- state$def1
  if (any(l == -Inf)) {
    stop("some latent edges have llr = -Inf (impossible under the measurement model)",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
#' @export
latent_multigraph_block_state <- function(graph, nested = TRUE, blocks = NULL,
                                          latent_weights = NULL,
                                          degree_corrected = TRUE,
                                          degree_prior = c("distributed", "uniform"),
                                          self_loops = is.null(type), q_max = Inf,
                                          type = NULL) {
  graph_pointer(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  obs_edges <- graph_edges(graph)
  m <- nrow(obs_edges)
  .uncertain_build_state(
    .MODEL_LATENT_MULTI, "latent_multigraph", graph, obs_edges,
    numeric(m), numeric(m), 0, 0, c(1, 1, 1, 1), NaN, NaN,
    nested, blocks, obs_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
}

# ---------------------------------------------------------------------------
# Latent Poisson state with a measurement hook (rgraphtool extension)

.MEAS_FAMILIES <- c(erased = 0L, binary = 1L, table = 2L,
                    poisson = 3L, detection = 4L, negbin = 5L)
.MEAS_COUNT_FAMILIES <- c("poisson", "detection", "negbin")

.meas_dyads <- function(dyads) {
  if (is.data.frame(dyads)) dyads <- as.matrix(dyads[, 1:2, drop = FALSE])
  if (!is.matrix(dyads) || ncol(dyads) != 2L || !is.numeric(dyads) || anyNA(dyads)) {
    stop("dyads must be a two-column numeric matrix or data.frame", call. = FALSE)
  }
  dimnames(dyads) <- NULL
  dyads
}

.meas_table <- function(x, what) {
  if (!is.numeric(x) || length(x) < 1L || any(is.nan(x)) || any(x == Inf)) {
    stop(sprintf("%s must hold log-likelihoods for w = 0, 1, ...: finite or -Inf", what),
         call. = FALSE)
  }
  if (all(x == -Inf)) stop(sprintf("%s has no possible multiplicity", what), call. = FALSE)
  as.numeric(x)
}

# Count families: one row of `dyads` per dyad and sampling occasion. Returns
# the unique dyads, the records the engine reads (one per dyad, plus a last
# one for unlisted dyads when default_exposure is given), the terms of the
# log-likelihood that do not depend on the multiplicities, and the dyads with
# data, which start as edges. `group` is the grouping of the rows by dyad
# from an earlier call with the same dyads and occasions
# (set_dyad_measurement()), which saves building it again.
.meas_counts <- function(family, dyads, count, detected, exposure, occasion,
                         shape, fp_rate, default_exposure, group = NULL) {
  n_row <- nrow(dyads)
  num <- function(x, what, lower = 0) {
    if (!is.numeric(x) || length(x) != n_row || anyNA(x) || any(!is.finite(x)) || any(x < lower)) {
      stop(sprintf("%s must be a finite numeric vector >= %g with one value per row of dyads",
                   what, lower), call. = FALSE)
    }
    as.numeric(x)
  }
  eps <- if (is.null(exposure)) rep(1, n_row) else num(exposure, "exposure")
  q <- if (is.null(fp_rate)) 0 else fp_rate
  q_max <- if (family == "detection") 1 else Inf
  if (!is.numeric(q) || length(q) != 1L || is.na(q) || q < 0 || q >= q_max) {
    stop(if (family == "detection") "fp_rate must be a probability in [0, 1)" else
      "fp_rate must be a single non-negative rate", call. = FALSE)
  }
  if (is.null(group)) {
    key <- paste(dyads[, 1L], dyads[, 2L])
    first <- !duplicated(key)
    if (!is.null(occasion)) {
      if (length(occasion) != n_row) stop("occasion must have one value per row of dyads", call. = FALSE)
      if (anyDuplicated(paste(key, occasion))) {
        stop("a dyad has two rows for the same occasion", call. = FALSE)
      }
    }
    group <- list(f = match(key, key[first]), nd = sum(first), dyads = dyads[first, , drop = FALSE])
  }
  f <- group$f
  nd <- group$nd
  de <- default_exposure
  has_def <- !is.null(de)
  if (has_def && (!is.numeric(de) || anyNA(de) || any(!is.finite(de)) || any(de < 0))) {
    stop("default_exposure must hold finite non-negative exposures, one per occasion", call. = FALSE)
  }
  sum_by <- function(x) cpp_group_sum(as.numeric(x), f, nd)   # sums per dyad
  lmul <- function(n, l) ifelse(n > 0, n * l, 0)          # n * l with 0 * -Inf = 0
  csr <- function(keep) {                                 # rows kept, grouped by dyad
    o <- order(f[keep])
    list(rows = which(keep)[o],
         offsets = as.integer(c(0L, cumsum(tabulate(f[keep], nd)))))
  }
  if (family == "detection") {
    if (is.null(detected) && !is.null(count)) detected <- count > 0
    if (is.null(detected) || length(detected) != n_row || anyNA(detected)) {
      stop("detected must be a logical vector with one value per row of dyads", call. = FALSE)
    }
    det <- as.logical(detected)
    D <- sum_by(as.numeric(det)); n_occ <- tabulate(f, nd)
    cs <- csr(det)
    rec <- list(offsets = cs$offsets, eps = eps[cs$rows], U = sum_by(eps * !det),
                l0 = lmul(D, log(q)) + lmul(n_occ - D, log1p(-q)))
    if (has_def) {
      rec$offsets <- c(rec$offsets, rec$offsets[nd + 1L])
      rec$U <- c(rec$U, sum(de)); rec$l0 <- c(rec$l0, length(de) * log1p(-q))
    }
    const <- 0
    start <- D > 0
  } else {
    if (is.null(count)) stop("count is needed: the number of events per row of dyads", call. = FALSE)
    n <- num(count, "count")
    if (any(n != floor(n))) stop("count must hold whole numbers", call. = FALSE)
    if (any(n > 0 & eps == 0)) stop("counts above zero on occasions with zero exposure", call. = FALSE)
    N <- sum_by(n)
    l0 <- sum_by(lmul(n, log(q) + log(pmax(eps, .Machine$double.xmin))) - q * eps)
    const <- -sum(lgamma(n + 1))
    start <- N > 0
    if (family == "poisson") {
      # log w and log q terms only: n log(eps) is a constant here
      l0 <- lmul(N, log(q)) - q * sum_by(eps)
      const <- const + sum(lmul(n, log(pmax(eps, .Machine$double.xmin))))
      rec <- list(N = N, E = sum_by(eps), l0 = l0)
      if (has_def) rec <- list(N = c(N, 0), E = c(rec$E, sum(de)), l0 = c(l0, -q * sum(de)))
    } else {
      if (!is.numeric(shape) || length(shape) != 1L || is.na(shape) || !is.finite(shape) || shape <= 0) {
        stop("shape must be a single positive number (the negative binomial shape)", call. = FALSE)
      }
      cs <- csr(eps > 0)
      cpos <- sum_by((lgamma(n + shape) - lgamma(shape) + shape * log(shape)) * (eps > 0))
      rec <- list(offsets = cs$offsets, eps = eps[cs$rows], n = n[cs$rows], cpos = cpos,
                  phi = as.numeric(shape), l0 = l0)
      if (has_def) {
        dp <- de[de > 0]
        rec$offsets <- c(rec$offsets, rec$offsets[nd + 1L] + length(dp))
        rec$eps <- c(rec$eps, dp); rec$n <- c(rec$n, numeric(length(dp)))
        rec$cpos <- c(rec$cpos, length(dp) * shape * log(shape))
        rec$l0 <- c(rec$l0, -q * sum(de))
      }
    }
  }
  rec$has_default <- has_def
  list(dyads = group$dyads, rec = rec, const = const, start = start, group = group)
}

#' @noRd
#' @export
dyad_measurement <- function(family = c("erased", "binary", "table",
                                        "poisson", "detection", "negbin"),
                             dyads, llr = NULL, table = NULL,
                             count = NULL, detected = NULL, exposure = NULL,
                             occasion = NULL, shape = NULL, fp_rate = NULL,
                             default = NULL, default_exposure = NULL,
                             log_lik_const = 0) {
  family <- match.arg(family)
  .dyad_measurement(family, dyads, llr, table, count, detected, exposure, occasion, shape,
                    fp_rate, default, default_exposure, log_lik_const)
}

.dyad_measurement <- function(family, dyads, llr, table, count, detected, exposure, occasion,
                              shape, fp_rate, default, default_exposure, log_lik_const,
                              group = NULL) {
  dyads <- .meas_dyads(dyads)
  n <- nrow(dyads)
  if (!is.numeric(log_lik_const) || length(log_lik_const) != 1L || !is.finite(log_lik_const)) {
    stop("log_lik_const must be a single finite number", call. = FALSE)
  }
  args <- list(family = family, dyads = dyads, llr = llr, table = table, count = count,
               detected = detected, exposure = exposure, occasion = occasion, shape = shape,
               fp_rate = fp_rate, default = default, default_exposure = default_exposure,
               log_lik_const = log_lik_const)
  counts <- family %in% .MEAS_COUNT_FAMILIES
  unused <- if (counts) c("llr", "table", "default") else
    c("count", "detected", "exposure", "occasion", "shape", "fp_rate", "default_exposure")
  given <- unused[!vapply(args[unused], is.null, TRUE)]
  if (length(given)) {
    stop(sprintf("the %s family does not take %s", family, paste(given, collapse = ", ")),
         call. = FALSE)
  }
  out <- list(family = family, dyads = dyads, llr = numeric(n), llr_default = 0,
              log_lik_const = as.numeric(log_lik_const), start = NULL,
              cpp = list(family = unname(.MEAS_FAMILIES[[family]])), args = args)
  if (family == "erased") {
    if (!is.null(llr) || !is.null(table) || !is.null(default)) {
      stop("the erased family takes only dyads (the observed edges)", call. = FALSE)
    }
    out$start <- rep(TRUE, n)
  } else if (family == "binary") {
    if (!is.numeric(llr) || length(llr) != n || any(is.nan(llr))) {
      stop("llr must be a numeric vector with one value per row of dyads", call. = FALSE)
    }
    if (is.null(default)) default <- -Inf
    if (!is.numeric(default) || length(default) != 1L || is.nan(default) || default == Inf) {
      stop("default must be a single log-likelihood ratio below Inf (-Inf: unlisted dyads are never edges)",
           call. = FALSE)
    }
    out$llr <- as.numeric(llr)
    out$llr_default <- as.numeric(default)
  } else if (family == "table") {
    if (is.matrix(table)) table <- lapply(seq_len(nrow(table)), function(i) table[i, ])
    if (!is.list(table) || length(table) != n) {
      stop("table must be a list with one vector per row of dyads, or a matrix with one row per dyad",
           call. = FALSE)
    }
    table <- lapply(table, .meas_table, what = "every element of table")
    out$cpp$offsets <- as.integer(c(0L, cumsum(lengths(table))))
    out$cpp$values <- as.numeric(unlist(table, use.names = FALSE))
    out$cpp$default <- numeric(0)
    if (!is.null(default)) {
      out$cpp$default <- .meas_table(default, "default")
      if (out$cpp$default[1L] == -Inf) {
        stop("default must allow w = 0 (unlisted dyads start without an edge)", call. = FALSE)
      }
    }
  } else {
    cm <- .meas_counts(family, dyads, count, detected, exposure, occasion, shape, fp_rate,
                       default_exposure, group)
    out$group <- cm$group
    out$dyads <- cm$dyads
    out$llr <- numeric(nrow(cm$dyads))
    out$cpp <- c(out$cpp, cm$rec)
    out$log_lik_const <- out$log_lik_const + cm$const
    out$start <- cm$start
  }
  structure(out, class = "rgraphtool_dyad_measurement")
}

#' @noRd
#' @export
latent_poisson_block_state <- function(graph, measurement, nested = TRUE, blocks = NULL,
                                       latent_edges = NULL, latent_weights = NULL,
                                       degree_corrected = TRUE,
                                       degree_prior = c("distributed", "uniform"),
                                       self_loops = FALSE, q_max = Inf, type = NULL) {
  graph_pointer(graph)
  if (!inherits(measurement, "rgraphtool_dyad_measurement")) {
    stop("measurement must come from dyad_measurement()", call. = FALSE)
  }
  N <- graph_num_vertices(graph)
  vtype <- .uncertain_resolve_type(graph, type, self_loops)
  dyads <- .uncertain_validate_edges_mat(measurement$dyads, N, "the measurement's dyads")
  directed <- isTRUE(graph$directed)
  dk <- if (directed) paste(dyads[, 1L], dyads[, 2L]) else
    paste(pmin(dyads[, 1L], dyads[, 2L]), pmax(dyads[, 1L], dyads[, 2L]))
  if (anyDuplicated(dk)) {
    stop("the measurement lists a dyad more than once (for an undirected graph, give each dyad in one orientation)",
         call. = FALSE)
  }
  if (!isTRUE(self_loops) && any(dyads[, 1L] == dyads[, 2L])) {
    stop("the measurement lists self-loops, but self_loops = FALSE", call. = FALSE)
  }
  if (!is.null(vtype) && nrow(dyads) > 0L && any(vtype[dyads[, 1L]] == vtype[dyads[, 2L]])) {
    stop("the measurement's dyads must join vertices of different bipartite types", call. = FALSE)
  }
  # the starting latent network: the dyads with data for erased and count
  # measurements, else the graph's edges
  if (is.null(latent_edges)) {
    latent_edges <- if (is.null(measurement$start)) graph_edges(graph) else
      dyads[measurement$start, , drop = FALSE]
  }
  st <- .uncertain_build_state(
    .MODEL_LATENT_POISSON, "latent_poisson", graph, dyads,
    measurement$llr, numeric(nrow(dyads)), measurement$llr_default, measurement$log_lik_const,
    c(1, 1, 1, 1), NaN, NaN, nested, blocks, latent_edges, latent_weights,
    degree_corrected, match.arg(degree_prior), self_loops, q_max, vtype
  )
  st$meas <- measurement$cpp
  st$family <- measurement$family
  st$measurement <- measurement
  .latent_poisson_check(st)
  st
}

.latent_poisson_check <- function(st) {
  if (!is.finite(uncertain_description_length(st, sbm = FALSE))) {
    stop("the latent network is impossible under the measurement: set latent_edges and latent_weights",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
#' @export
set_dyad_measurement <- function(state, ...) {
  .check_uncertain_state(state)
  if (!identical(state$model, "latent_poisson")) {
    stop("set_dyad_measurement() requires a state from latent_poisson_block_state()", call. = FALSE)
  }
  new <- list(...)
  args <- state$measurement$args
  ok <- setdiff(names(args), c("family", "dyads", "occasion"))
  if (!length(new) || is.null(names(new)) || !all(names(new) %in% ok)) {
    stop(sprintf("set_dyad_measurement() replaces: %s", paste(ok, collapse = ", ")), call. = FALSE)
  }
  args[names(new)] <- new
  # dyads and occasions stay, so the grouping of the rows by dyad is reused
  m <- do.call(.dyad_measurement, c(args, list(group = state$measurement$group)))
  state$obs_v1 <- m$llr
  state$def1 <- m$llr_default
  state$def2 <- m$log_lik_const
  state$meas <- m$cpp
  state$measurement <- m
  .latent_poisson_check(state)
  state
}

#' @noRd
#' @export
edge_multiplicity_probabilities <- function(state, edges, w_max = 10L, log = FALSE,
                                            epsilon = 1e-8) {
  .check_uncertain_state(state)
  if (!identical(state$model, "latent_poisson")) {
    stop("edge_multiplicity_probabilities() requires a state from latent_poisson_block_state()",
         call. = FALSE)
  }
  w_max <- as.integer(w_max)
  if (length(w_max) != 1L || is.na(w_max) || w_max < 0L) stop("w_max must be >= 0", call. = FALSE)
  qmat <- .uncertain_validate_edges_mat(edges, state$n_vertices, "edges")
  lp <- cpp_uncertain_edge_mult_probs(
    state$model_code, state$n_vertices, state$directed, state$self_loops,
    state$obs_edges, state$obs_v1, state$obs_v2,
    state$def1, state$def2, state$hparams, state$lp, state$lq,
    state$latent_edges, state$latent_weights,
    state$bs, state$degree_corrected, state$dist,
    qmat, w_max, as.numeric(epsilon), state$q_max, .uncertain_vtype(state), .uncertain_meas(state),
    edge_prior = .edge_count_vec(state$edge_count_prior)
  )
  colnames(lp) <- paste0("w", 0:w_max)
  if (isTRUE(log)) lp else exp(lp)
}

#' @noRd
#' @export
multiplicity_marginals <- function(x) {
  if (!inherits(x, "rgraphtool_reconstruction")) {
    stop("x must come from reconstruct_network()", call. = FALSE)
  }
  st <- x$state
  e <- x$edges
  key <- function(a, b) if (isTRUE(st$directed)) paste(a, b) else paste(pmin(a, b), pmax(a, b))
  d <- st$obs_edges
  extra <- !key(e$from, e$to) %in% key(d[, 1L], d[, 2L])
  out <- data.frame(from = c(d[, 1L], e$from[extra]), to = c(d[, 2L], e$to[extra]))
  i <- match(key(out$from, out$to), key(e$from, e$to))
  val <- function(v) ifelse(is.na(i), 0, v[i])
  out$p_edge <- val(e$prob)
  out$mean_w <- val(e$mean_weight)
  out$sd_w <- val(e$sd_weight)
  out
}

#' @export
print.rgraphtool_dyad_measurement <- function(x, ...) {
  cat(sprintf("<rgraphtool_dyad_measurement> family \"%s\", %d dyads\n", x$family, nrow(x$dyads)))
  invisible(x)
}

# The measurement of a latent Poisson state, NULL for every other model.
.uncertain_meas <- function(state) state$meas

# States built before bipartite support have no vtype field.
.uncertain_vtype <- function(state) {
  if (is.null(state$vtype)) integer(0) else as.integer(state$vtype)
}

.check_uncertain_state <- function(state) {
  if (!inherits(state, "rgraphtool_uncertain_block_state")) {
    stop("state must be created by measured_block_state(), mixed_measured_block_state(), uncertain_block_state(), llr_block_state(), latent_multigraph_block_state(), or latent_poisson_block_state()",
         call. = FALSE)
  }
}

#' @noRd
#' @export
uncertain_description_length <- function(state, sbm = TRUE, density = FALSE,
                                         aE = 1, breakdown = FALSE) {
  .check_uncertain_state(state)
  res <- cpp_uncertain_entropy(
    state$model_code, state$n_vertices, state$directed, state$self_loops,
    state$obs_edges, state$obs_v1, state$obs_v2,
    state$def1, state$def2, state$hparams, state$lp, state$lq,
    state$latent_edges, state$latent_weights,
    state$bs, state$degree_corrected, state$dist,
    isTRUE(sbm), isTRUE(density), as.numeric(aE), state$q_max,
    .uncertain_vtype(state), .uncertain_meas(state),
    edge_prior = .edge_count_vec(state$edge_count_prior)
  )
  if (isTRUE(breakdown)) return(res)
  as.numeric(res$total)
}

#' @noRd
#' @export
measured_error_posterior <- function(state) {
  .check_uncertain_state(state)
  if (!identical(state$model, "measured")) {
    stop("measured_error_posterior() requires a measured_block_state()", call. = FALSE)
  }
  res <- cpp_uncertain_entropy(
    state$model_code, state$n_vertices, state$directed, state$self_loops,
    state$obs_edges, state$obs_v1, state$obs_v2,
    state$def1, state$def2, state$hparams, state$lp, state$lq,
    state$latent_edges, state$latent_weights,
    state$bs, state$degree_corrected, state$dist,
    FALSE, FALSE, 1.0, state$q_max, .uncertain_vtype(state), .uncertain_meas(state),
    edge_prior = .edge_count_vec(state$edge_count_prior)
  )
  pa <- res$p_posterior[1L]; pb <- res$p_posterior[2L]
  qa <- res$q_posterior[1L]; qb <- res$q_posterior[2L]
  list(
    p_alpha = pa, p_beta = pb,
    p_mean = pa / (pa + pb),
    p_sd = sqrt(pa * pb / ((pa + pb)^2 * (pa + pb + 1))),
    q_alpha = qa, q_beta = qb,
    q_mean = qa / (qa + qb),
    q_sd = sqrt(qa * qb / ((qa + qb)^2 * (qa + qb + 1)))
  )
}

#' @noRd
#' @export
edge_probabilities <- function(state, edges, log = TRUE, epsilon = 1e-8) {
  .check_uncertain_state(state)
  qmat <- .uncertain_validate_edges_mat(edges, state$n_vertices, "edges")
  lp <- cpp_uncertain_edge_probs(
    state$model_code, state$n_vertices, state$directed, state$self_loops,
    state$obs_edges, state$obs_v1, state$obs_v2,
    state$def1, state$def2, state$hparams, state$lp, state$lq,
    state$latent_edges, state$latent_weights,
    state$bs, state$degree_corrected, state$dist,
    qmat, as.numeric(epsilon), state$q_max, .uncertain_vtype(state), .uncertain_meas(state),
    edge_prior = .edge_count_vec(state$edge_count_prior)
  )
  if (isTRUE(log)) lp else exp(lp)
}

.uncertain_init_sbm_bs <- function(state) {
  N <- state$n_vertices
  if (N <= 1L || nrow(state$latent_edges) == 0L) return(state$bs)
  vtype <- .uncertain_vtype(state)
  typed <- length(vtype) > 0L
  # Only auto-initialize from the trivial partition: a single block, or one
  # block per type for a bipartite state.
  b0 <- state$bs[[1L]]
  trivial <- if (typed) {
    all(tapply(b0, vtype, function(x) length(unique(x))) == 1L)
  } else {
    length(unique(b0)) == 1L
  }
  if (!trivial) return(state$bs)
  g_lat <- graph_create(N, directed = state$directed)
  if (nrow(state$latent_edges) > 0L) {
    # Expand multiplicity (cap at 10 for fast initialization)
    w <- pmin(state$latent_weights, 10L)
    idx <- rep.int(seq_len(nrow(state$latent_edges)), w)
    graph_add_edges(g_lat, state$latent_edges[idx, , drop = FALSE])
  }
  if (typed) {
    fit <- if (state$nested) {
      minimize_nested_bipartite_blockmodel_dl(
        g_lat, type = as.logical(vtype),
        degree_corrected = state$degree_corrected,
        degree_prior = state$degree_prior
      )
    } else {
      minimize_bipartite_blockmodel_dl(
        g_lat, type = as.logical(vtype),
        degree_corrected = state$degree_corrected,
        degree_prior = state$degree_prior
      )
    }
    return(.uncertain_typed_bs(fit, vtype, state$nested))
  }
  if (state$nested) {
    fit <- minimize_nested_blockmodel_dl(
      g_lat, degree_corrected = state$degree_corrected,
      degree_prior = state$degree_prior
    )
    lapply(fit$levels, as.integer)
  } else {
    fit <- minimize_blockmodel_dl(
      g_lat, degree_corrected = state$degree_corrected,
      degree_prior = state$degree_prior
    )
    list(as.integer(fit$blocks))
  }
}

#' @noRd
#' @export
reconstruct_network <- function(state, nsamples = 200L, burnin = 100L, thin = 1L,
                                beta = 1, pedges = 0.5, ph = 0.1, hstep = 1,
                                c = 1, d = 0.01, init_sbm = TRUE,
                                collect_partitions = FALSE, threshold = 0.5,
                                heat_bath = 0.5, epsilon = 1e-8,
                                merge_split = TRUE, sbm_proposals = FALSE) {
  .check_uncertain_state(state)
  if (!is.logical(merge_split) || length(merge_split) != 1L || is.na(merge_split)) {
    stop("merge_split must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(sbm_proposals) || length(sbm_proposals) != 1L || is.na(sbm_proposals)) {
    stop("sbm_proposals must be TRUE or FALSE", call. = FALSE)
  }
  heat_bath <- as.numeric(heat_bath)
  if (length(heat_bath) != 1L || is.na(heat_bath) || heat_bath < 0 || heat_bath > 1) {
    stop("heat_bath must be a probability", call. = FALSE)
  }
  epsilon <- as.numeric(epsilon)
  if (length(epsilon) != 1L || is.na(epsilon) || epsilon <= 0 || epsilon >= 1) {
    stop("epsilon must be in (0, 1)", call. = FALSE)
  }
  nsamples <- as.integer(nsamples)
  burnin <- as.integer(burnin)
  thin <- as.integer(thin)
  if (is.na(nsamples) || nsamples < 1L) stop("nsamples must be >= 1", call. = FALSE)
  if (is.na(burnin) || burnin < 0L) stop("burnin must be >= 0", call. = FALSE)
  if (is.na(thin) || thin < 1L) stop("thin must be >= 1", call. = FALSE)

  bs_start <- if (isTRUE(init_sbm)) .uncertain_init_sbm_bs(state) else state$bs
  res <- cpp_uncertain_reconstruct(
    state$model_code, state$n_vertices, state$directed, state$self_loops,
    state$obs_edges, state$obs_v1, state$obs_v2,
    state$def1, state$def2, state$hparams, state$lp, state$lq,
    state$latent_edges, state$latent_weights,
    bs_start, state$degree_corrected, state$dist,
    nsamples, burnin, thin, as.numeric(beta),
    as.numeric(pedges), as.numeric(ph), as.numeric(hstep),
    as.numeric(c), as.numeric(d), isTRUE(collect_partitions), state$q_max,
    .uncertain_vtype(state), .uncertain_meas(state), heat_bath, epsilon,
    edge_prior = .edge_count_vec(state$edge_count_prior),
    merge_split = if (merge_split) 3L else 0L, sbm_proposals = sbm_proposals
  )

  edge_df <- data.frame(
    from = res$from,
    to = res$to,
    prob = res$prob,
    mean_weight = res$mean_weight,
    sd_weight = sqrt(pmax(0, res$mean_weight_sq - res$mean_weight^2)),
    stringsAsFactors = FALSE
  )
  if (nrow(edge_df) > 0L) {
    ord <- order(-edge_df$prob, edge_df$from, edge_df$to)
    edge_df <- edge_df[ord, , drop = FALSE]
    rownames(edge_df) <- NULL
  }

  g_cons <- graph_create(state$n_vertices, directed = state$directed)
  keep <- edge_df$prob >= threshold
  if (any(keep)) {
    sub_df <- edge_df[keep, , drop = FALSE]
    emat <- cbind(as.integer(sub_df$from), as.integer(sub_df$to))
    graph_add_edges(g_cons, emat, properties = list(
      prob = sub_df$prob,
      mean_weight = sub_df$mean_weight
    ))
  }

  new_state <- state
  new_state$latent_edges <- res$final_edges
  new_state$latent_weights <- as.integer(res$final_weights)
  new_state$bs <- res$final_bs
  new_state$hparams <- res$final_hparams

  out <- list(
    model = state$model,
    edges = edge_df,
    consensus_graph = g_cons,
    threshold = threshold,
    state = new_state,
    p_posterior = res$p_posterior,
    q_posterior = res$q_posterior,
    p_samples = res$p_samples,
    q_samples = res$q_samples,
    h_samples = if (length(res$h_samples)) {
      matrix(res$h_samples, ncol = 4L, byrow = TRUE,
             dimnames = list(NULL, c("alpha", "beta", "mu", "nu")))
    } else NULL,
    final_hparams = res$final_hparams,
    entropies = res$entropies,
    entropy = res$entropy,
    dS = res$dS,
    nattempts = res$nattempts,
    nmoves = res$nmoves,
    merge_split = res$merge_split,
    edge_proposals = res$edge_proposals
  )
  if (isTRUE(collect_partitions)) out$partitions <- res$partitions
  structure(out, class = "rgraphtool_reconstruction")
}

#' @noRd
#' @export
latent_multigraph <- function(graph, epsilon = 1e-8, max_niter = 0L, type = NULL) {
  ptr <- graph_pointer(graph)
  vtype <- .uncertain_resolve_type(graph, type, FALSE)
  if (!is.numeric(epsilon) || length(epsilon) != 1L || is.na(epsilon) || epsilon <= 0) {
    stop("epsilon must be a positive number", call. = FALSE)
  }
  max_niter <- as.integer(max_niter)
  if (is.na(max_niter) || max_niter < 0L) stop("max_niter must be >= 0", call. = FALSE)
  res <- cpp_latent_multigraph_em(ptr, as.numeric(epsilon), max_niter,
                                 if (is.null(vtype)) integer(0) else vtype)
  edf <- data.frame(
    from = res$edges[, 1L],
    to = res$edges[, 2L],
    weight = res$weights,
    is_self_loop = res$edges[, 1L] == res$edges[, 2L],
    stringsAsFactors = FALSE
  )
  structure(
    list(
      edges = edf,
      theta_out = res$theta_out,
      theta_in = res$theta_in,
      niter = res$niter,
      delta = res$delta,
      directed = isTRUE(graph$directed)
    ),
    class = "rgraphtool_latent_multigraph"
  )
}

#' @noRd
#' @export
predict_edges <- function(x, candidates, nsamples = 100L, burnin = 50L, thin = 1L,
                          nested = TRUE, degree_corrected = TRUE,
                          degree_prior = c("distributed", "uniform"),
                          self_loops = FALSE, epsilon = 1e-8) {
  degree_prior <- match.arg(degree_prior)
  if (inherits(x, "rgraphtool_uncertain_block_state")) {
    N <- x$n_vertices
    cand_mat <- .uncertain_validate_edges_mat(candidates, N, "candidates")
    rec <- reconstruct_network(
      x, nsamples = nsamples, burnin = burnin, thin = thin,
      init_sbm = TRUE, collect_partitions = FALSE
    )
    cond_lp <- edge_probabilities(rec$state, cand_mat, log = TRUE, epsilon = epsilon)
    key_fn <- function(u, v, dir) {
      if (!dir) {
        a <- pmin(u, v); b <- pmax(u, v)
      } else {
        a <- u; b <- v
      }
      paste0(a, ":", b)
    }
    m_keys <- key_fn(rec$edges$from, rec$edges$to, x$directed)
    c_keys <- key_fn(cand_mat[, 1L], cand_mat[, 2L], x$directed)
    idx <- match(c_keys, m_keys)
    marg_prob <- ifelse(is.na(idx), 0, rec$edges$prob[idx])
    res_df <- data.frame(
      from = cand_mat[, 1L],
      to = cand_mat[, 2L],
      prob = marg_prob,
      conditional_prob = exp(cond_lp),
      log_prob = cond_lp,
      stringsAsFactors = FALSE
    )
    return(structure(
      list(predictions = res_df, model = x$model, nsamples = as.integer(nsamples),
           reconstruction = rec),
      class = "rgraphtool_edge_prediction"
    ))
  }

  # Graph or fitted SBM state: pure SBM posterior edge prediction
  if (inherits(x, "rgraphtool_nested_block_state")) {
    graph <- x$graph
    nested <- TRUE
    degree_corrected <- isTRUE(x$degree_corrected)
    degree_prior <- x$degree_prior
    fit <- x
  } else if (inherits(x, "rgraphtool_block_state")) {
    graph <- x$graph
    nested <- FALSE
    degree_corrected <- isTRUE(x$degree_corrected)
    degree_prior <- x$degree_prior
    fit <- x
  } else {
    graph_pointer(x)
    graph <- x
    fit <- if (isTRUE(nested)) {
      minimize_nested_blockmodel_dl(graph, degree_corrected = degree_corrected,
                                    degree_prior = degree_prior)
    } else {
      minimize_blockmodel_dl(graph, degree_corrected = degree_corrected,
                             degree_prior = degree_prior)
    }
  }

  N <- graph_num_vertices(graph)
  directed <- isTRUE(graph$directed)
  cand_mat <- .uncertain_validate_edges_mat(candidates, N, "candidates")
  K <- nrow(cand_mat)
  obs_e <- graph_edges(graph)

  nsamples <- as.integer(nsamples)
  burnin <- as.integer(burnin)
  thin <- as.integer(thin)
  if (is.na(nsamples) || nsamples < 1L) stop("nsamples must be >= 1", call. = FALSE)

  post <- sample_posterior(fit, nsamples = nsamples, burnin = burnin, thin = thin)
  parts <- post$samples

  # Under MODEL_UNCERTAIN with q = 0.5 everywhere, measurement log-odds are identically 0,
  # so cpp_uncertain_edge_probs computes exact pure-SBM log P(w_uv >= 1 | G_{\uv}, b).
  empty_obs <- matrix(integer(0), nrow = 0L, ncol = 2L)
  obs_w <- rep(1L, nrow(obs_e))
  dist_flag <- identical(degree_prior, "distributed")

  prob_sum <- numeric(K)
  lprob_mat <- matrix(NA_real_, nrow = K, ncol = nsamples)
  for (s in seq_len(nsamples)) {
    bs_s <- if (isTRUE(nested)) {
      lapply(parts[[s]], as.integer)
    } else {
      list(as.integer(parts[[s]]))
    }
    lp_s <- cpp_uncertain_edge_probs(
      .MODEL_UNCERTAIN, N, directed, isTRUE(self_loops),
      empty_obs, numeric(0), numeric(0),
      0.5, 0.0, c(1, 1, 1, 1), NaN, NaN,
      obs_e, obs_w, bs_s,
      isTRUE(degree_corrected), dist_flag,
      cand_mat, as.numeric(epsilon), Inf, integer(0)
    )
    lprob_mat[, s] <- lp_s
    prob_sum <- prob_sum + exp(lp_s)
  }
  mean_prob <- prob_sum / nsamples
  # Exact log-mean-exp for numerical stability
  max_lp <- apply(lprob_mat, 1L, max)
  log_mean_prob <- ifelse(
    is.finite(max_lp),
    max_lp + log(rowMeans(exp(lprob_mat - max_lp))),
    -Inf
  )

  # Mark which candidates are currently observed in graph
  ek <- function(u, v) {
    if (!directed) paste0(pmin(u, v), ":", pmax(u, v)) else paste0(u, ":", v)
  }
  obs_set <- unique(ek(obs_e[, 1L], obs_e[, 2L]))
  is_obs <- ek(cand_mat[, 1L], cand_mat[, 2L]) %in% obs_set

  res_df <- data.frame(
    from = cand_mat[, 1L],
    to = cand_mat[, 2L],
    observed = is_obs,
    prob = mean_prob,
    log_prob = log_mean_prob,
    stringsAsFactors = FALSE
  )

  structure(
    list(
      predictions = res_df,
      model = if (isTRUE(nested)) "nested_sbm" else "flat_sbm",
      nsamples = nsamples,
      fit = fit
    ),
    class = "rgraphtool_edge_prediction"
  )
}

#' @noRd
#' @export
evaluate_edge_prediction <- function(scores, labels, threshold = 0.5) {
  if (inherits(scores, "rgraphtool_edge_prediction")) {
    scores <- scores$predictions$prob
  }
  if (!is.numeric(scores) || anyNA(scores)) {
    stop("scores must be a numeric vector without NAs", call. = FALSE)
  }
  if (is.logical(labels)) labels <- as.integer(labels)
  if (!is.numeric(labels) || length(labels) != length(scores) ||
      anyNA(labels) || !all(labels %in% c(0, 1))) {
    stop("labels must be a binary (0/1 or logical) vector matching scores", call. = FALSE)
  }
  n <- length(scores)
  n_pos <- sum(labels == 1)
  n_neg <- sum(labels == 0)
  if (n_pos == 0 || n_neg == 0) {
    stop("labels must contain at least one positive (1) and one negative (0)", call. = FALSE)
  }

  # Exact ROC-AUC via Mann-Whitney U with exact tie averaging
  ranks <- rank(scores, ties.method = "average")
  roc_auc <- (sum(ranks[labels == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)

  # Build exact ROC & PR curves across unique score thresholds
  ord <- order(-scores)
  s_ord <- scores[ord]
  y_ord <- labels[ord]
  tp_cum <- cumsum(y_ord == 1)
  fp_cum <- cumsum(y_ord == 0)
  # Keep last index of each tied score group
  last_in_tie <- c(which(diff(s_ord) != 0), n)
  tp_u <- tp_cum[last_in_tie]
  fp_u <- fp_cum[last_in_tie]
  thr_u <- s_ord[last_in_tie]

  tpr <- c(0, tp_u / n_pos)
  fpr <- c(0, fp_u / n_neg)
  roc_df <- data.frame(threshold = c(Inf, thr_u), fpr = fpr, tpr = tpr)

  prec_u <- tp_u / (tp_u + fp_u)
  rec_u <- tp_u / n_pos
  pr_df <- data.frame(threshold = c(Inf, thr_u), recall = c(0, rec_u),
                      precision = c(1, prec_u))
  # Step-function / trapezoidal PR-AUC (average precision)
  drec <- diff(c(0, rec_u))
  pr_auc <- sum(drec * prec_u)

  # Thresholded confusion matrix metrics
  pred <- as.integer(scores >= threshold)
  tp <- sum(pred == 1L & labels == 1)
  fp <- sum(pred == 1L & labels == 0)
  tn <- sum(pred == 0L & labels == 0)
  fn <- sum(pred == 0L & labels == 1)
  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  recall <- tp / (tp + fn)
  f1 <- if (!is.na(precision) && (precision + recall) > 0) {
    2 * precision * recall / (precision + recall)
  } else NA_real_
  accuracy <- (tp + tn) / n
  brier <- mean((scores - labels)^2)

  structure(
    list(
      roc_auc = roc_auc,
      pr_auc = pr_auc,
      threshold = threshold,
      precision = precision,
      recall = recall,
      f1 = f1,
      accuracy = accuracy,
      brier = brier,
      confusion = c(tp = tp, fp = fp, tn = tn, fn = fn),
      roc = roc_df,
      pr = pr_df
    ),
    class = "rgraphtool_edge_evaluation"
  )
}

#' @noRd
#' @export
print.rgraphtool_uncertain_block_state <- function(x, ...) {
  cat(sprintf("<rgraphtool_uncertain_block_state (%s, %s, %s)>\n",
              x$model,
              if (x$directed) "directed" else "undirected",
              if (x$nested) "nested" else "flat"))
  cat(sprintf("  Vertices: %d | Observed dyads: %d | Latent edges: %d (total weight %d)\n",
              x$n_vertices, nrow(x$obs_edges), nrow(x$latent_edges),
              sum(x$latent_weights)))
  cat(sprintf("  Blocks (level 1): %d | Degree-corrected: %s\n",
              length(unique(x$bs[[1L]])), if (x$degree_corrected) "TRUE" else "FALSE"))
  invisible(x)
}

#' @noRd
#' @export
print.rgraphtool_reconstruction <- function(x, ...) {
  cat(sprintf("<rgraphtool_reconstruction (%s)>\n", x$model))
  cat(sprintf("  Marginal edges observed: %d | Consensus edges (p >= %.2f): %d\n",
              nrow(x$edges), x$threshold, graph_num_edges(x$consensus_graph)))
  cat(sprintf("  Final description length: %.4f | Moves: %.0f / %.0f\n",
              x$entropy, x$nmoves, x$nattempts))
  if (identical(x$model, "measured") && length(x$p_samples) > 0L) {
    cat(sprintf("  Posterior mean FN rate (p): %.4f | FP rate (q): %.4f\n",
                mean(x$p_samples), mean(x$q_samples)))
  }
  invisible(x)
}

#' @noRd
#' @export
print.rgraphtool_latent_multigraph <- function(x, ...) {
  n_non <- sum(!x$edges$is_self_loop)
  n_sl <- sum(x$edges$is_self_loop & x$edges$weight > 0)
  cat(sprintf("<rgraphtool_latent_multigraph (%s)>\n",
              if (x$directed) "directed" else "undirected"))
  cat(sprintf("  Simple edges: %d | Nonzero self-loops: %d | Total expected weight: %.3f\n",
              n_non, n_sl, sum(x$edges$weight)))
  cat(sprintf("  EM iterations: %d | Final delta: %.3e\n", x$niter, x$delta))
  invisible(x)
}

#' @noRd
#' @export
print.rgraphtool_edge_prediction <- function(x, ...) {
  cat(sprintf("<rgraphtool_edge_prediction (%s, %d posterior samples)>\n",
              x$model, x$nsamples))
  cat(sprintf("  Candidate dyads: %d | Mean predicted prob: %.4f\n",
              nrow(x$predictions), mean(x$predictions$prob)))
  invisible(x)
}

#' @noRd
#' @export
print.rgraphtool_edge_evaluation <- function(x, ...) {
  cat("<rgraphtool_edge_evaluation>\n")
  cat(sprintf("  ROC-AUC: %.4f | PR-AUC: %.4f | Brier: %.4f\n",
              x$roc_auc, x$pr_auc, x$brier))
  cat(sprintf("  At threshold %.2f -> Precision: %.4f | Recall: %.4f | F1: %.4f | Acc: %.4f\n",
              x$threshold, x$precision, x$recall, x$f1, x$accuracy))
  invisible(x)
}
