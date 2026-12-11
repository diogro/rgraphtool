# Milestone 15a/15b: bipartite latent multigraphs, and the latent Poisson
# state with a measurement hook (families erased, binary, table). The count
# families are an rgraphtool extension with no graph-tool 3.9 counterpart, so
# the anchors are the existing states and exact enumeration.

lp_ref_graph <- function(directed = FALSE) {
  g <- graph_create(7L, directed = directed)
  graph_add_edges(g, matrix(c(1L, 2L, 2L, 3L, 3L, 1L, 4L, 5L, 5L, 6L, 6L, 4L, 3L, 4L),
                            ncol = 2L, byrow = TRUE))
  g
}

lp_bip_graph <- function(seed = 1L, n1 = 5L, n2 = 7L, p = 0.4) {
  set.seed(seed)
  repeat {
    inc <- matrix(stats::rbinom(n1 * n2, 1L, p), n1, n2)
    if (all(rowSums(inc) > 0L) && all(colSums(inc) > 0L)) break
  }
  bipartite_graph(inc, weight_mode = "binary")
}

lp_check_moves <- function(st, n = 200L) {
  rgraphtool:::cpp_uncertain_check_moves(
    st$model_code, st$n_vertices, st$directed, st$self_loops,
    st$obs_edges, st$obs_v1, st$obs_v2, st$def1, st$def2, st$hparams,
    st$lp, st$lq, st$latent_edges, st$latent_weights, st$bs,
    st$degree_corrected, st$dist, n, Inf, st$vtype, st$meas)
}

lp_edge_dS <- function(st, q, dm) {
  rgraphtool:::cpp_uncertain_edge_dS(
    st$model_code, st$n_vertices, st$directed, st$self_loops,
    st$obs_edges, st$obs_v1, st$obs_v2, st$def1, st$def2, st$hparams,
    st$lp, st$lq, st$latent_edges, st$latent_weights, st$bs,
    st$degree_corrected, st$dist, q, as.integer(dm), Inf, st$vtype, st$meas)
}

test_that("15a: latent_multigraph_block_state takes a bipartite type", {
  g <- lp_bip_graph()
  type <- graph_vertex_property(g, "type")
  el <- graph_edges(g)
  w <- rep(c(1L, 2L, 3L), length.out = nrow(el))
  b0 <- ifelse(type, 3L, 1L) + (seq_along(type) %% 2L)
  for (nest in c(FALSE, TRUE)) {
    st <- latent_multigraph_block_state(g, type = "type", nested = nest, blocks = b0,
                                        latent_weights = w)
    expect_false(st$self_loops)
    # erased measurements carry no likelihood, so the description length is
    # that of a bipartite state with flat log-likelihood ratios on the same network
    ref <- llr_block_state(g, el, numeric(nrow(el)), type = "type", nested = nest,
                           blocks = b0, latent_weights = w)
    expect_equal(uncertain_description_length(st), uncertain_description_length(ref),
                 tolerance = 1e-12)
    expect_equal(uncertain_description_length(st, sbm = FALSE), 0)
    set.seed(5)
    expect_lt(max(lp_check_moves(st)), 1e-10)
  }
  st <- latent_multigraph_block_state(g, type = "type")
  expect_equal(length(unique(st$bs[[1L]])), 2L)          # one group per type to start
  set.seed(6)
  rec <- reconstruct_network(st, nsamples = 80L, burnin = 80L)
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  expect_setequal(key(rec$edges$from, rec$edges$to), key(el[, 1L], el[, 2L]))
  expect_true(all(rec$edges$prob == 1))                  # observed dyads keep w >= 1
  expect_true(all(rec$edges$mean_weight >= 1))
  lev <- rec$state$bs[[1L]]
  expect_true(all(tapply(type, lev, function(x) length(unique(x))) == 1L))
  expect_error(latent_multigraph_block_state(g, type = "type", self_loops = TRUE), "self_loops")
  expect_error(latent_multigraph_block_state(lp_ref_graph(), type = rep(c(TRUE, FALSE), length.out = 7L)),
               "bipartite")
  # without a type nothing changes: self-loops stay on by default
  expect_true(latent_multigraph_block_state(lp_ref_graph())$self_loops)
})

test_that("15a: latent_multigraph EM on a bipartite graph solves its fixed point", {
  for (dir in c(FALSE, TRUE)) {
    g <- lp_bip_graph(seed = 2L)
    type <- graph_vertex_property(g, "type")
    el <- graph_edges(g)
    if (dir) {
      gd <- graph_create(length(type), directed = TRUE)
      graph_add_edges(gd, rbind(el, el[seq(1L, nrow(el), by = 2L), 2:1]))
      g <- gd
    }
    em <- latent_multigraph(g, epsilon = 1e-13, type = type)
    expect_false(any(em$edges$is_self_loop))
    expect_equal(nrow(em$edges), nrow(graph_edges(g)))
    lam <- em$theta_out[em$edges$from] * em$theta_in[em$edges$to]
    expect_equal(em$edges$weight, lam / (1 - exp(-lam)), tolerance = 1e-10)
    # M-step: theta_out[u] * sum of theta_in over the other type = expected degree
    N <- length(type)
    d_out <- as.numeric(tapply(em$edges$weight, factor(em$edges$from, seq_len(N)), sum))
    d_in <- as.numeric(tapply(em$edges$weight, factor(em$edges$to, seq_len(N)), sum))
    d_out[is.na(d_out)] <- 0; d_in[is.na(d_in)] <- 0
    if (!dir) { d_out <- d_out + d_in; d_in <- d_out }
    other_in <- ifelse(type, sum(em$theta_in[!type]), sum(em$theta_in[type]))
    other_out <- ifelse(type, sum(em$theta_out[!type]), sum(em$theta_out[type]))
    expect_equal(em$theta_out * other_in, d_out, tolerance = 1e-8)
    expect_equal(em$theta_in * other_out, d_in, tolerance = 1e-8)
    expect_true(all(em$edges$weight >= 1))
  }
  # no type: the unipartite result with its self-loop rows is unchanged
  expect_equal(sum(latent_multigraph(lp_ref_graph())$edges$is_self_loop), 7L)
})

test_that("15b: the erased family reproduces latent_multigraph_block_state", {
  cases <- list(list(g = lp_ref_graph(FALSE), type = NULL, loops = TRUE),
                list(g = lp_ref_graph(TRUE), type = NULL, loops = TRUE),
                list(g = lp_ref_graph(FALSE), type = NULL, loops = FALSE),
                list(g = lp_bip_graph(), type = "type", loops = FALSE))
  for (cs in cases) {
    g <- cs$g; el <- graph_edges(g); N <- graph_num_vertices(g)
    w <- rep(c(2L, 1L, 3L), length.out = nrow(el))
    b0 <- if (is.null(cs$type)) c(1L, 1L, 1L, 2L, 2L, 2L, 3L) else
      ifelse(graph_vertex_property(g, "type"), 3L, 1L) + (seq_len(N) %% 2L)
    for (nest in c(FALSE, TRUE)) {
      old <- latent_multigraph_block_state(g, nested = nest, blocks = b0, latent_weights = w,
                                           self_loops = cs$loops, type = cs$type)
      new <- latent_poisson_block_state(g, dyad_measurement("erased", el), nested = nest,
                                        blocks = b0, latent_weights = w,
                                        self_loops = cs$loops, type = cs$type)
      expect_equal(uncertain_description_length(new), uncertain_description_length(old),
                   tolerance = 1e-12)
      expect_equal(uncertain_description_length(new, sbm = FALSE), 0)
      # every observed dyad up and down, every vertex pair up, and self-loops
      q <- rbind(el, el, t(utils::combn(N, 2L)), cbind(seq_len(N), seq_len(N)))
      dm <- c(rep(1L, nrow(el)), rep(-1L, nrow(el)), rep(1L, choose(N, 2L) + N))
      a <- lp_edge_dS(old, q, dm); b <- lp_edge_dS(new, q, dm)
      expect_identical(is.finite(a), is.finite(b))
      expect_equal(b[is.finite(b)], a[is.finite(a)], tolerance = 1e-12)
      expect_gt(sum(is.finite(a)), nrow(el))
      set.seed(7)
      expect_lt(max(lp_check_moves(new)), 1e-10)
    }
  }
})

test_that("15b: the binary family reproduces llr_block_state", {
  for (bip in c(FALSE, TRUE)) for (dir in if (bip) FALSE else c(FALSE, TRUE)) {
    g <- if (bip) lp_bip_graph(seed = 3L) else lp_ref_graph(dir)
    N <- graph_num_vertices(g)
    type <- if (bip) "type" else NULL
    tv <- if (bip) graph_vertex_property(g, "type") else NULL
    all_d <- if (bip) as.matrix(expand.grid(which(!tv), which(tv))) else
      if (dir) as.matrix(subset(expand.grid(u = seq_len(N), v = seq_len(N)), u != v)) else
        t(utils::combn(N, 2L))
    dimnames(all_d) <- NULL
    set.seed(8)
    listed <- all_d[sort(sample(nrow(all_d), ceiling(0.7 * nrow(all_d)))), , drop = FALSE]
    llr <- stats::rnorm(nrow(listed), 0, 2)
    b0 <- if (bip) ifelse(tv, 3L, 1L) + (seq_len(N) %% 2L) else c(1L, 1L, 1L, 2L, 2L, 2L, 3L)
    # a starting network on listed dyads, with multiplicities above one
    le <- listed[seq(1L, nrow(listed), by = 2L), , drop = FALSE]
    lw <- rep(c(1L, 2L, 1L, 3L), length.out = nrow(le))
    for (def in c(-Inf, -1.5)) for (nest in c(FALSE, TRUE)) {
      old <- llr_block_state(g, listed, llr, llr_default = def, log_lik_const = -12.5,
                             nested = nest, blocks = b0, latent_edges = le, latent_weights = lw,
                             type = type)
      new <- latent_poisson_block_state(
        g, dyad_measurement("binary", listed, llr = llr, default = def, log_lik_const = -12.5),
        nested = nest, blocks = b0, latent_edges = le, latent_weights = lw, type = type)
      for (sbm in c(TRUE, FALSE)) {
        expect_equal(uncertain_description_length(new, sbm = sbm),
                     uncertain_description_length(old, sbm = sbm), tolerance = 1e-12)
      }
      q <- rbind(all_d, le)
      dm <- c(rep(1L, nrow(all_d)), rep(-1L, nrow(le)))
      a <- lp_edge_dS(old, q, dm); b <- lp_edge_dS(new, q, dm)
      expect_identical(is.finite(a), is.finite(b))
      expect_equal(b[is.finite(b)], a[is.finite(a)], tolerance = 1e-12)
      expect_equal(edge_probabilities(new, listed), edge_probabilities(old, listed),
                   tolerance = 1e-10)
      set.seed(9)
      expect_lt(max(lp_check_moves(new)), 1e-10)
    }
  }
})

test_that("15b: table measurements score every multiplicity, incrementally", {
  g <- lp_bip_graph(seed = 4L)
  tv <- graph_vertex_property(g, "type")
  all_d <- as.matrix(expand.grid(which(!tv), which(tv))); dimnames(all_d) <- NULL
  set.seed(10)
  listed <- all_d[sort(sample(nrow(all_d), 25L)), ]
  tab <- lapply(seq_len(nrow(listed)), function(i) stats::rnorm(sample(2:6, 1L)))
  b0 <- ifelse(tv, 3L, 1L) + (seq_along(tv) %% 2L)
  le <- listed[1:10, ]; lw <- rep(1L, 10L)
  for (def in list(NULL, c(0, -2, -5))) for (nest in c(FALSE, TRUE)) {
    m <- dyad_measurement("table", listed, table = tab, default = def, log_lik_const = 3)
    st <- latent_poisson_block_state(g, m, type = "type", nested = nest, blocks = b0,
                                     latent_edges = le, latent_weights = lw)
    # measurement part by hand: listed dyads at their w, the rest at w = 0
    ll <- sum(vapply(seq_len(nrow(listed)), function(i) tab[[i]][if (i <= 10L) 2L else 1L], 0))
    ll0 <- if (is.null(def)) 0 else def[1L]
    expect_equal(uncertain_description_length(st, sbm = FALSE),
                 -(3 + ll + (nrow(all_d) - nrow(listed)) * ll0), tolerance = 1e-12)
    # a move changes the measurement term at every w, not only at zero
    d <- lp_edge_dS(st, listed[c(1L, 1L), ], c(1L, -1L))
    sbm_only <- lp_edge_dS(llr_block_state(g, all_d, numeric(nrow(all_d)), type = "type", nested = nest,
                                           blocks = b0, latent_edges = le, latent_weights = lw),
                           listed[c(1L, 1L), ], c(1L, -1L))
    if (length(tab[[1L]]) >= 3L) expect_equal(d[1L] - sbm_only[1L], -(tab[[1L]][3L] - tab[[1L]][2L]), tolerance = 1e-12)
    expect_equal(d[2L] - sbm_only[2L], -(tab[[1L]][1L] - tab[[1L]][2L]), tolerance = 1e-12)
    set.seed(11)
    expect_lt(max(lp_check_moves(st, 400L)), 1e-10)
    # above its table a dyad cannot go
    cap <- lengths(tab) - 1L
    set.seed(12)
    rec <- reconstruct_network(st, nsamples = 40L, burnin = 40L)
    fin <- rec$state
    i <- match(paste(fin$latent_edges[, 1L], fin$latent_edges[, 2L]), paste(listed[, 1L], listed[, 2L]))
    expect_true(all(fin$latent_weights[!is.na(i)] <= cap[i[!is.na(i)]]))
    if (!is.null(def)) expect_true(all(fin$latent_weights[is.na(i)] <= 2L))
    expect_true(is.finite(uncertain_description_length(fin)))
  }
})

test_that("15b: the sampler matches exact enumeration over multiplicities", {
  for (dims in list(c(2L, 2L, 4L), c(2L, 3L, 3L))) {
    n1 <- dims[1L]; n2 <- dims[2L]; W <- dims[3L]
    g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
    tv <- graph_vertex_property(g, "type")
    dy <- as.matrix(expand.grid(which(!tv), which(tv))); dimnames(dy) <- NULL
    nd <- nrow(dy)
    set.seed(20 + n2)
    tab <- matrix(stats::rnorm(nd * (W + 1L), 0, 1.2), nd, W + 1L)
    m <- dyad_measurement("table", dy, table = tab)
    make <- function(w) latent_poisson_block_state(
      g, m, type = "type", nested = FALSE, blocks = tv + 1L, degree_corrected = TRUE,
      latent_edges = dy[w > 0L, , drop = FALSE], latent_weights = w[w > 0L])
    grid <- as.matrix(expand.grid(rep(list(0:W), nd)))
    S <- apply(grid, 1L, function(w) uncertain_description_length(make(as.integer(w))))
    P <- exp(-(S - min(S))); P <- P / sum(P)
    exact_p <- colSums(P * (grid > 0L)); exact_w <- colSums(P * grid)

    set.seed(30 + n2)
    rec <- reconstruct_network(make(rep(1L, nd)), nsamples = 40000L, burnin = 2000L, thin = 2L,
                               pedges = 1, init_sbm = FALSE)
    i <- match(paste(dy[, 1L], dy[, 2L]), paste(pmin(rec$edges$from, rec$edges$to),
                                                pmax(rec$edges$from, rec$edges$to)))
    got_p <- ifelse(is.na(i), 0, rec$edges$prob[i]); got_w <- ifelse(is.na(i), 0, rec$edges$mean_weight[i])
    expect_lt(max(abs(got_p - exact_p)), 0.02)
    expect_lt(max(abs(got_w - exact_w)), 0.05)
    # the conditional edge probability is exact given the rest of the network
    st <- make(rep(1L, nd))
    w_alt <- lapply(0:W, function(k) { w <- rep(1L, nd); w[1L] <- k; w })
    S1 <- vapply(w_alt, function(w) uncertain_description_length(make(w)), 0)
    p1 <- exp(-(S1 - min(S1))); p1 <- p1 / sum(p1)
    expect_equal(edge_probabilities(st, dy[1L, , drop = FALSE], log = FALSE), 1 - p1[1L],
                 tolerance = 1e-8)
  }
})

test_that("15b: measurements and the latent Poisson state validate their inputs", {
  g <- lp_bip_graph()
  tv <- graph_vertex_property(g, "type")
  el <- graph_edges(g)
  expect_output(print(dyad_measurement("erased", el)), "erased")
  expect_error(dyad_measurement("erased", el, llr = 1), "only dyads")
  expect_error(dyad_measurement("binary", el, llr = 1), "one value per row")
  expect_error(dyad_measurement("binary", el, llr = numeric(nrow(el)), default = Inf), "below Inf")
  expect_error(dyad_measurement("table", el, table = list(1)), "one vector per row")
  expect_error(dyad_measurement("table", el[1:2, ], table = list(c(0, NaN), 0)), "finite or -Inf")
  expect_error(dyad_measurement("table", el[1:2, ], table = list(c(-Inf, -Inf), 0)), "no possible")
  expect_error(dyad_measurement("table", el[1:2, ], table = list(0, 0), default = c(-Inf, 0)), "allow w = 0")
  expect_error(dyad_measurement("binary", el, llr = numeric(nrow(el)), log_lik_const = NA), "log_lik_const")
  expect_error(latent_poisson_block_state(g, list()), "dyad_measurement")
  expect_error(latent_poisson_block_state(g, dyad_measurement("erased", rbind(el, el[1L, ])), type = "type"),
               "more than once")
  same <- matrix(which(!tv)[1:2], 1L)
  expect_error(latent_poisson_block_state(g, dyad_measurement("erased", same), type = "type"),
               "different bipartite types")
  expect_error(latent_poisson_block_state(g, dyad_measurement("erased", cbind(1L, 1L))), "self-loops")
  # starting network impossible: an observed dyad without an edge, a capped dyad above its cap
  expect_error(latent_poisson_block_state(g, dyad_measurement("erased", el), type = "type",
                                          latent_edges = el[-1L, ]), "impossible under the measurement")
  expect_error(latent_poisson_block_state(g, dyad_measurement("table", el, table = rep(list(c(0, 0)), nrow(el))),
                                          type = "type", latent_weights = rep(2L, nrow(el))),
               "impossible under the measurement")
  # an empty dyad list: no data anywhere, only the prior
  st <- latent_poisson_block_state(g, dyad_measurement("table", el[0L, , drop = FALSE], table = list()),
                                   type = "type")
  expect_equal(uncertain_description_length(st, sbm = FALSE), 0)
  expect_output(print(st), "latent_poisson")
  # directed bipartite
  gd <- graph_create(length(tv), directed = TRUE); graph_add_edges(gd, el)
  std <- latent_poisson_block_state(gd, dyad_measurement("binary", rbind(el, el[, 2:1]),
                                                         llr = rep(c(2, -1), each = nrow(el))),
                                    type = tv)
  set.seed(13)
  expect_lt(max(lp_check_moves(std)), 1e-10)
})

# ---------------------------------------------------------------------------
# 15c: count families, set_dyad_measurement(), multiplicity outputs

# occasions for every cross-type dyad of a bipartite graph, with a latent w
lp_count_data <- function(seed = 1L, n1 = 4L, n2 = 5L, n_occ = 3L) {
  set.seed(seed)
  g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
  tv <- graph_vertex_property(g, "type")
  dy <- as.matrix(expand.grid(which(!tv), which(tv))); dimnames(dy) <- NULL
  nd <- nrow(dy)
  w <- stats::rpois(nd, 0.8)
  rows <- rep(seq_len(nd), each = n_occ)
  eps <- stats::runif(length(rows), 0.3, 2)
  eps[c(2L, 7L)] <- 0                                # occasions without exposure
  list(g = g, tv = tv, dy = dy, w = w, rows = rows, eps = eps,
       occ = rep(seq_len(n_occ), nd))
}

test_that("15c: count families give the full log-likelihood of the data", {
  d <- lp_count_data()
  q <- 0.05; phi <- 0.7
  mu <- ifelse(d$w[d$rows] > 0, d$w[d$rows], q) * d$eps
  set.seed(40)
  n <- stats::rpois(length(mu), mu)
  det <- n > 0
  pair <- d$dy[d$rows, ]
  le <- d$dy[d$w > 0, , drop = FALSE]; lw <- d$w[d$w > 0]
  b0 <- d$tv + 1L
  make <- function(m, ...) latent_poisson_block_state(d$g, m, type = "type", nested = FALSE, blocks = b0,
                                                      latent_edges = le, latent_weights = lw, ...)
  edge <- d$w[d$rows] > 0

  st <- make(dyad_measurement("poisson", pair, count = n, exposure = d$eps, occasion = d$occ, fp_rate = q))
  expect_equal(uncertain_description_length(st, sbm = FALSE), -sum(stats::dpois(n, mu, log = TRUE)),
               tolerance = 1e-10)
  set.seed(41); expect_lt(max(lp_check_moves(st, 400L)), 1e-9)

  st <- make(dyad_measurement("negbin", pair, count = n, exposure = d$eps, shape = phi, fp_rate = q))
  ll <- ifelse(edge, stats::dnbinom(n, size = phi, mu = mu, log = TRUE), stats::dpois(n, mu, log = TRUE))
  expect_equal(uncertain_description_length(st, sbm = FALSE), -sum(ll), tolerance = 1e-10)
  set.seed(42); expect_lt(max(lp_check_moves(st, 400L)), 1e-9)

  # detection: a link is detected with 1 - exp(-w eps), a non-link with q per occasion
  pd <- ifelse(edge, 1 - exp(-mu), q)
  ok <- !(det & pd == 0)                             # detected at zero exposure: not under this w
  det2 <- det & ok
  st <- make(dyad_measurement("detection", pair, detected = det2, exposure = d$eps, fp_rate = q))
  expect_equal(uncertain_description_length(st, sbm = FALSE),
               -sum(ifelse(det2, log(pd), log1p(-pd))), tolerance = 1e-10)
  set.seed(43); expect_lt(max(lp_check_moves(st, 400L)), 1e-9)
  # counts can stand in for detections
  st_c <- make(dyad_measurement("detection", pair, count = as.numeric(det2), exposure = d$eps, fp_rate = q))
  expect_equal(uncertain_description_length(st_c), uncertain_description_length(st), tolerance = 1e-12)
})

test_that("15c: the poisson family equals its own table, and unlisted dyads take the default exposure", {
  d <- lp_count_data(seed = 2L)
  q <- 0.1
  set.seed(44)
  n <- stats::rpois(length(d$rows), ifelse(d$w[d$rows] > 0, d$w[d$rows], q) * d$eps)
  keep_dy <- seq_len(nrow(d$dy)) %% 3L != 0L          # a third of the dyads are not listed
  rk <- keep_dy[d$rows]
  n[!rk] <- 0
  N <- as.numeric(rowsum(n, d$rows)); E <- as.numeric(rowsum(d$eps, d$rows))
  de <- c(0.5, 1.5)
  W <- 30L
  ll_tab <- function(N, E) c(ifelse(N > 0, N * log(q), 0) - q * E, N * log(seq_len(W)) - seq_len(W) * E)
  le <- d$dy[N > 0, , drop = FALSE]; lw <- pmax(d$w[N > 0], 1L)
  mp <- dyad_measurement("poisson", d$dy[d$rows[rk], ], count = n[rk], exposure = d$eps[rk],
                         fp_rate = q, default_exposure = de)
  mt <- dyad_measurement("table", d$dy[keep_dy, ], table = lapply(which(keep_dy), function(i) ll_tab(N[i], E[i])),
                         default = ll_tab(0, sum(de)), log_lik_const = mp$log_lik_const)
  for (nest in c(FALSE, TRUE)) {
    sp <- latent_poisson_block_state(d$g, mp, type = "type", nested = nest, latent_edges = le, latent_weights = lw)
    stt <- latent_poisson_block_state(d$g, mt, type = "type", nested = nest, latent_edges = le, latent_weights = lw)
    expect_equal(uncertain_description_length(sp), uncertain_description_length(stt), tolerance = 1e-10)
    qd <- rbind(d$dy, le); dm <- c(rep(1L, nrow(d$dy)), rep(-1L, nrow(le)))
    expect_equal(lp_edge_dS(sp, qd, dm), lp_edge_dS(stt, qd, dm), tolerance = 1e-10)
    expect_equal(edge_probabilities(sp, d$dy), edge_probabilities(stt, d$dy), tolerance = 1e-8)
    expect_equal(edge_multiplicity_probabilities(sp, d$dy, w_max = 6L),
                 edge_multiplicity_probabilities(stt, d$dy, w_max = 6L), tolerance = 1e-8)
  }
  # the default: dyads with data start as edges with weight one
  sp <- latent_poisson_block_state(d$g, mp, type = "type")
  expect_equal(nrow(sp$latent_edges), sum(N[keep_dy] > 0))
  # no default exposure: unlisted dyads carry no data
  m0 <- dyad_measurement("poisson", d$dy[d$rows[rk], ], count = n[rk], exposure = d$eps[rk], fp_rate = q)
  s0 <- latent_poisson_block_state(d$g, m0, type = "type", nested = FALSE)
  un <- d$dy[!keep_dy, , drop = FALSE]
  flat <- latent_poisson_block_state(d$g, dyad_measurement("table", d$dy[0L, , drop = FALSE], table = list()),
                                     type = "type", nested = FALSE, latent_edges = s0$latent_edges,
                                     latent_weights = s0$latent_weights)
  expect_equal(lp_edge_dS(s0, un, rep(1L, nrow(un))), lp_edge_dS(flat, un, rep(1L, nrow(un))),
               tolerance = 1e-10)
})

test_that("15c: multiplicity marginals and conditionals match exact enumeration", {
  g <- bipartite_graph(matrix(1, 2L, 2L), weight_mode = "binary")
  dy <- cbind(c(1L, 2L, 1L, 2L), c(3L, 3L, 4L, 4L))
  rows <- rep(1:4, each = 2L)
  eps <- 2.5 * c(1, 0.5, 0.8, 0.8, 1.2, 0.4, 0.6, 1)   # enough exposure for light tails
  n <- c(2, 1, 0, 0, 4, 1, 0, 1)
  W <- 14L
  for (fam in c("poisson", "negbin")) {
    m <- if (fam == "poisson") dyad_measurement(fam, dy[rows, ], count = n, exposure = eps, fp_rate = 0.05) else
      dyad_measurement(fam, dy[rows, ], count = n, exposure = eps, shape = 6, fp_rate = 0.05)
    make <- function(w) latent_poisson_block_state(
      g, m, type = "type", nested = FALSE, blocks = c(1L, 1L, 2L, 2L),
      latent_edges = dy[w > 0L, , drop = FALSE], latent_weights = w[w > 0L])
    grid <- as.matrix(expand.grid(rep(list(0:W), 4L)))
    S <- apply(grid, 1L, function(w) uncertain_description_length(make(as.integer(w))))
    P <- exp(-(S - min(S))); P <- P / sum(P)
    ex_p <- colSums(P * (grid > 0L)); ex_w <- colSums(P * grid)
    ex_sd <- sqrt(colSums(P * grid^2) - ex_w^2)
    expect_lt(max(colSums(P * (grid == W))), 1e-4)       # the truncation carries no mass

    set.seed(50)
    rec <- reconstruct_network(make(c(1L, 0L, 1L, 1L)), nsamples = 60000L, burnin = 3000L, thin = 2L,
                               pedges = 1, init_sbm = FALSE)
    mm <- multiplicity_marginals(rec)
    expect_identical(names(mm), c("from", "to", "p_edge", "mean_w", "sd_w"))
    expect_equal(unname(as.matrix(mm[, 1:2])), unname(dy))
    expect_lt(max(abs(mm$p_edge - ex_p)), 0.02)
    expect_lt(max(abs(mm$mean_w - ex_w)), 0.06)
    expect_lt(max(abs(mm$sd_w - ex_sd)), 0.06)

    st <- make(c(2L, 0L, 3L, 1L))
    pm <- edge_multiplicity_probabilities(st, dy, w_max = 8L)
    expect_equal(dim(pm), c(4L, 9L))
    for (j in 1:4) {
      Sj <- vapply(0:W, function(k) { w <- c(2L, 0L, 3L, 1L); w[j] <- k; uncertain_description_length(make(w)) }, 0)
      # compared over the first nine weights, so that neither truncation matters
      pj <- exp(-(Sj - min(Sj)))[1:9]
      expect_equal(unname(pm[j, ]) / sum(pm[j, ]), pj / sum(pj), tolerance = 1e-8)
      expect_gt(sum(pm[j, ]), 0.99)
      expect_lte(sum(pm[j, ]), 1 + 1e-12)
    }
    expect_equal(1 - pm[, 1L], unname(edge_probabilities(st, dy, log = FALSE)), tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(exp(edge_multiplicity_probabilities(st, dy, w_max = 3L, log = TRUE)), pm[, 1:4], tolerance = 1e-6)   # the normaliser is summed to epsilon
  }
})

test_that("15c: set_dyad_measurement replaces parameters and keeps the latent state", {
  d <- lp_count_data(seed = 3L)
  set.seed(60)
  n <- stats::rpois(length(d$rows), ifelse(d$w[d$rows] > 0, d$w[d$rows], 0.05) * d$eps)
  pair <- d$dy[d$rows, ]
  st <- latent_poisson_block_state(
    d$g, dyad_measurement("negbin", pair, count = n, exposure = d$eps, shape = 1, fp_rate = 0.05),
    type = "type", nested = FALSE)
  set.seed(61)
  st <- reconstruct_network(st, nsamples = 20L, burnin = 50L)$state
  eps2 <- d$eps * 1.7
  st2 <- set_dyad_measurement(st, exposure = eps2, shape = 0.4, fp_rate = 0.01)
  fresh <- latent_poisson_block_state(
    d$g, dyad_measurement("negbin", pair, count = n, exposure = eps2, shape = 0.4, fp_rate = 0.01),
    type = "type", nested = FALSE, blocks = st$bs, latent_edges = st$latent_edges,
    latent_weights = st$latent_weights)
  expect_equal(uncertain_description_length(st2), uncertain_description_length(fresh), tolerance = 1e-12)
  expect_identical(st2$latent_edges, st$latent_edges)
  expect_identical(st2$bs, st$bs)
  expect_false(isTRUE(all.equal(uncertain_description_length(st2), uncertain_description_length(st))))
  # a Gibbs-style loop keeps running
  set.seed(62)
  expect_s3_class(reconstruct_network(st2, nsamples = 5L, burnin = 5L, init_sbm = FALSE), "rgraphtool_reconstruction")
  expect_error(set_dyad_measurement(st, dyads = pair), "replaces")
  expect_error(set_dyad_measurement(st), "replaces")
  expect_error(set_dyad_measurement(st, shape = -1), "positive")
  expect_error(set_dyad_measurement(llr_block_state(d$g, d$dy, numeric(nrow(d$dy)), type = "type"), llr = 1),
               "latent_poisson_block_state")
  # binary and table measurements can be replaced too
  sb <- latent_poisson_block_state(d$g, dyad_measurement("binary", d$dy, llr = rep(0.5, nrow(d$dy))), type = "type")
  sb2 <- set_dyad_measurement(sb, llr = rep(-0.5, nrow(d$dy)))
  expect_equal(uncertain_description_length(sb2, sbm = FALSE) - uncertain_description_length(sb, sbm = FALSE),
               nrow(sb$latent_edges))
  # a replacement that forbids the current network is refused
  sp <- latent_poisson_block_state(
    d$g, dyad_measurement("poisson", pair, count = n, exposure = d$eps, fp_rate = 0.05),
    type = "type", nested = FALSE, latent_edges = d$dy[0L, , drop = FALSE])
  expect_error(set_dyad_measurement(sp, fp_rate = 0), "impossible under the measurement")
})

test_that("15c: counts recover a simulated weighted bipartite network", {
  set.seed(70)
  n1 <- 10L; n2 <- 12L
  gp <- rep(1:2, each = n1 / 2L); gq <- rep(1:2, each = n2 / 2L)
  rate <- outer(gp, gq, function(a, b) ifelse(a == b, 1.6, 0.08))
  w <- matrix(stats::rpois(n1 * n2, rate), n1, n2)
  g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
  tv <- graph_vertex_property(g, "type")
  dy <- as.matrix(expand.grid(which(!tv), which(tv))); dimnames(dy) <- NULL
  wv <- w[cbind(dy[, 1L], dy[, 2L] - n1)]
  rows <- rep(seq_len(nrow(dy)), each = 4L)
  eps <- stats::runif(length(rows), 0.5, 1.5)
  n <- stats::rpois(length(rows), ifelse(wv[rows] > 0, wv[rows], 0.02) * eps)
  st <- latent_poisson_block_state(
    g, dyad_measurement("poisson", dy[rows, ], count = n, exposure = eps, fp_rate = 0.02), type = "type")
  rec <- reconstruct_network(st, nsamples = 300L, burnin = 300L, thin = 2L)
  mm <- multiplicity_marginals(rec)
  expect_gt(stats::cor(mm$mean_w, wv), 0.9)
  expect_lt(abs(sum(mm$mean_w) - sum(wv)) / sum(wv), 0.15)
  auc <- mean(outer(mm$p_edge[wv > 0], mm$p_edge[wv == 0], ">") + 0.5 * outer(mm$p_edge[wv > 0], mm$p_edge[wv == 0], "=="))
  expect_gt(auc, 0.9)
  # central 90% intervals from the exact conditionals of the final state cover about nominally
  pm <- edge_multiplicity_probabilities(rec$state, dy, w_max = 25L)
  cdf <- t(apply(pm, 1L, cumsum))
  lo <- apply(cdf, 1L, function(x) which(x >= 0.05)[1L] - 1L); hi <- apply(cdf, 1L, function(x) which(x >= 0.95)[1L] - 1L)
  expect_gt(mean(wv >= lo & wv <= hi), 0.85)
})

test_that("15c: count measurements validate their inputs", {
  dy <- cbind(c(1, 1, 2), c(3, 3, 3))
  expect_error(dyad_measurement("poisson", dy, exposure = c(1, 1, 1)), "count is needed")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), exposure = c(0, 1, 1)), "zero exposure")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0.5, 2)), "whole numbers")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, -2)), ">= 0")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), exposure = c(1, NA, 1)), "exposure")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), fp_rate = -1), "fp_rate")
  expect_error(dyad_measurement("detection", dy, detected = c(TRUE, FALSE, TRUE), fp_rate = 1), "probability")
  expect_error(dyad_measurement("detection", dy), "detected")
  expect_error(dyad_measurement("negbin", dy, count = c(1, 0, 2)), "shape")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), occasion = c(1, 1, 1)), "same occasion")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), default_exposure = -1), "default_exposure")
  expect_error(dyad_measurement("poisson", dy, count = c(1, 0, 2), llr = 1), "does not take llr")
  expect_error(dyad_measurement("binary", dy[c(1, 3), ], llr = c(0, 0), exposure = 1), "does not take exposure")
  m <- dyad_measurement("poisson", dy, count = c(1, 0, 2))      # exposure 1, no false positives
  expect_equal(nrow(m$dyads), 2L)
  g <- bipartite_graph(matrix(1, 2L, 1L), weight_mode = "binary")
  st <- latent_poisson_block_state(g, m, type = "type", nested = FALSE)
  # without false positives a recorded dyad must stay an edge
  expect_equal(unname(edge_probabilities(st, m$dyads, log = FALSE)), c(1, 1))
  expect_error(latent_poisson_block_state(g, m, type = "type", latent_edges = m$dyads[1L, , drop = FALSE]),
               "impossible under the measurement")
  # an undirected dyad given in both orientations
  expect_error(latent_poisson_block_state(g, dyad_measurement("poisson", rbind(c(1, 3), c(3, 1)), count = c(1, 1)),
                                          type = "type"), "one orientation")
  expect_error(edge_multiplicity_probabilities(llr_block_state(g, m$dyads, c(0, 0), type = "type"), m$dyads),
               "latent_poisson_block_state")
  expect_error(multiplicity_marginals(st), "reconstruct_network")
})

# ---------------------------------------------------------------------------
# 15d: heat-bath dyad updates

# two dyads with counts that put the multiplicities near 60 and 25
lp_big_w <- function() {
  g <- bipartite_graph(matrix(1, 1L, 2L), weight_mode = "binary")
  dy <- cbind(c(1L, 1L), c(2L, 3L))
  rows <- c(1L, 1L, 2L, 2L)
  m <- dyad_measurement("poisson", dy[rows, ], count = c(70, 50, 20, 31), exposure = c(1.1, 0.9, 1, 1),
                        fp_rate = 0.05)
  make <- function(w) latent_poisson_block_state(
    g, m, type = "type", nested = FALSE, blocks = c(1L, 2L, 2L),
    latent_edges = dy[w > 0L, , drop = FALSE], latent_weights = w[w > 0L])
  W <- 130L
  grid <- as.matrix(expand.grid(0:W, 0:W))
  S <- apply(grid, 1L, function(w) uncertain_description_length(make(as.integer(w))))
  P <- exp(-(S - min(S))); P <- P / sum(P)
  mean_w <- colSums(P * grid)
  list(dy = dy, make = make, mean_w = mean_w, sd_w = sqrt(colSums(P * grid^2) - mean_w^2),
       edge_mass = max(colSums(P * (grid == W))))
}

test_that("15d: heat-bath updates match enumeration at large multiplicities", {
  b <- lp_big_w()
  expect_lt(b$edge_mass, 1e-8)
  expect_gt(min(b$mean_w), 20)
  start <- b$make(c(1L, 1L))
  # pure heat-bath, from a start far from the mode and with a short burn-in
  set.seed(80)
  rec <- reconstruct_network(start, nsamples = 20000L, burnin = 20L, pedges = 1, init_sbm = FALSE, heat_bath = 1)
  mm <- multiplicity_marginals(rec)
  expect_equal(mm$p_edge, c(1, 1))
  expect_lt(max(abs(mm$mean_w - b$mean_w) / b$sd_w), 0.05)
  expect_lt(max(abs(mm$sd_w / b$sd_w - 1)), 0.05)
  # the entropy trace stays that of the state
  expect_equal(rec$entropies[length(rec$entropies)], uncertain_description_length(rec$state), tolerance = 1e-9)
  # mixed with the +/-1 moves
  set.seed(81)
  mm <- multiplicity_marginals(reconstruct_network(start, nsamples = 20000L, burnin = 20L, pedges = 1,
                                                   init_sbm = FALSE, heat_bath = 0.3))
  expect_lt(max(abs(mm$mean_w - b$mean_w) / b$sd_w), 0.05)
  # the +/-1 walk alone has not arrived after the same burn-in
  set.seed(82)
  slow <- reconstruct_network(start, nsamples = 1L, burnin = 5L, pedges = 1, init_sbm = FALSE, heat_bath = 0)
  fast <- reconstruct_network(start, nsamples = 1L, burnin = 5L, pedges = 1, init_sbm = FALSE, heat_bath = 1)
  expect_lt(sum(slow$state$latent_weights), 0.5 * sum(b$mean_w))
  expect_gt(sum(fast$state$latent_weights), 0.7 * sum(b$mean_w))
})

test_that("15d: the truncation tolerance of the heat bath has a small, bounded bias", {
  b <- lp_big_w()
  start <- b$make(c(60L, 25L))
  run <- function(eps, seed) {
    set.seed(seed)
    multiplicity_marginals(reconstruct_network(start, nsamples = 20000L, burnin = 20L, pedges = 1,
                                               init_sbm = FALSE, heat_bath = 1, epsilon = eps))
  }
  tight <- run(1e-12, 83L)
  expect_lt(max(abs(tight$mean_w - b$mean_w) / b$sd_w), 0.05)
  # a loose tolerance cuts the upper tail: the mean drops, by little
  loose <- run(1e-2, 84L)
  expect_true(all(loose$mean_w < b$mean_w))
  expect_lt(max((b$mean_w - loose$mean_w) / b$sd_w), 0.25)
  expect_error(reconstruct_network(start, epsilon = 0), "epsilon")
  expect_error(reconstruct_network(start, heat_bath = 2), "heat_bath")
})

test_that("15d: heat-bath updates respect forbidden multiplicities and the greedy limit", {
  g <- bipartite_graph(matrix(1, 2L, 2L), weight_mode = "binary")
  dy <- cbind(c(1L, 2L, 1L, 2L), c(3L, 3L, 4L, 4L))
  # only even multiplicities up to 8 are possible, and zero is not for the first dyad
  ev <- ifelse(0:8 %% 2L == 0L, 0, -Inf)
  tab <- list(replace(ev, 1L, -Inf), ev, ev + 0.3 * (0:8), ev)
  m <- dyad_measurement("table", dy, table = tab, default = c(0, -Inf))
  st <- latent_poisson_block_state(g, m, type = "type", nested = FALSE, blocks = c(1L, 1L, 2L, 2L),
                                   latent_edges = dy[1L, , drop = FALSE], latent_weights = 2L)
  seen <- integer(0)
  set.seed(85)
  for (r in 1:60) {
    st <- reconstruct_network(st, nsamples = 1L, burnin = 3L, pedges = 1, init_sbm = FALSE, heat_bath = 1)$state
    w <- st$latent_weights
    expect_true(all(w %% 2L == 0L & w <= 8L))
    expect_true(any(st$latent_edges[, 1L] == 1L & st$latent_edges[, 2L] == 3L))
    seen <- union(seen, w)
  }
  expect_setequal(seen, c(2L, 4L, 6L, 8L))             # jumps that +/-1 moves cannot make
  # erased: listed dyads keep w > 0 and unlisted ones stay empty
  se <- latent_poisson_block_state(g, dyad_measurement("erased", dy[c(1L, 4L), ]), type = "type", nested = FALSE)
  set.seed(86)
  re <- reconstruct_network(se, nsamples = 200L, burnin = 10L, heat_bath = 1)
  expect_equal(nrow(re$edges), 2L)
  expect_equal(re$edges$prob, c(1, 1))
  # beta = Inf: every update takes the conditional mode, so the entropy cannot rise
  b <- lp_count_data(seed = 5L)
  set.seed(87)
  n <- stats::rpois(length(b$rows), ifelse(b$w[b$rows] > 0, 6 * b$w[b$rows], 0.05) * b$eps)
  sg <- latent_poisson_block_state(
    b$g, dyad_measurement("poisson", b$dy[b$rows, ], count = n, exposure = b$eps, fp_rate = 0.05),
    type = "type", nested = FALSE)
  S0 <- uncertain_description_length(sg)
  rg <- reconstruct_network(sg, nsamples = 1L, burnin = 30L, pedges = 1, init_sbm = FALSE, beta = Inf, heat_bath = 1)
  S1 <- uncertain_description_length(rg$state)
  expect_lt(S1, S0)
  pm <- edge_multiplicity_probabilities(rg$state, b$dy, w_max = 60L)
  wf <- integer(nrow(b$dy))
  wf[match(paste(rg$state$latent_edges[, 1L], rg$state$latent_edges[, 2L]), paste(b$dy[, 1L], b$dy[, 2L]))] <-
    rg$state$latent_weights
  expect_equal(wf, unname(apply(pm, 1L, which.max)) - 1L)   # a fixed point of the mode update
})

test_that("the heat bath includes the edge-count prior", {
  # Regression: the full conditional of a multiplicity was built from the
  # measurement and the SBM only, so with set_edge_count_prior() the heat
  # bath and the Metropolis moves had different targets (TV 0.13 against
  # enumeration with heat_bath = 1, 0.005 with heat_bath = 0).
  n1 <- 2L; n2 <- 2L; W <- 4L
  g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
  tv <- graph_vertex_property(g, "type")
  dy <- as.matrix(expand.grid(which(!tv), which(tv))); dimnames(dy) <- NULL
  nd <- nrow(dy)
  set.seed(22)
  tab <- matrix(stats::rnorm(nd * (W + 1L), 0, 1.2), nd, W + 1L)
  m <- dyad_measurement("table", dy, table = tab)
  make <- function(w) set_edge_count_prior(latent_poisson_block_state(
    g, m, type = "type", nested = FALSE, blocks = tv + 1L, degree_corrected = TRUE,
    latent_edges = dy[w > 0L, , drop = FALSE], latent_weights = w[w > 0L]),
    "poisson", aE = 1.5)
  grid <- as.matrix(expand.grid(rep(list(0:W), nd)))
  S <- apply(grid, 1L, function(w) uncertain_description_length(make(as.integer(w))))
  P <- exp(-(S - min(S))); P <- P / sum(P)
  exact_p <- colSums(P * (grid > 0L)); exact_w <- colSums(P * grid)
  for (hb in c(0, 1)) {
    set.seed(32)
    rec <- reconstruct_network(make(rep(1L, nd)), nsamples = 40000L, burnin = 2000L, thin = 2L,
                               pedges = 1, init_sbm = FALSE, heat_bath = hb)
    i <- match(paste(dy[, 1L], dy[, 2L]), paste(pmin(rec$edges$from, rec$edges$to),
                                                pmax(rec$edges$from, rec$edges$to)))
    got_p <- ifelse(is.na(i), 0, rec$edges$prob[i])
    got_w <- ifelse(is.na(i), 0, rec$edges$mean_weight[i])
    expect_lt(max(abs(got_p - exact_p)), 0.02)
    expect_lt(max(abs(got_w - exact_w)), 0.05)
  }
  # and so does the conditional edge probability
  st <- make(rep(1L, nd))
  S1 <- vapply(0:W, function(k) uncertain_description_length(make(c(k, rep(1L, nd - 1L)))), 0)
  p1 <- exp(-(S1 - min(S1))); p1 <- p1 / sum(p1)
  expect_equal(edge_probabilities(st, dy[1L, , drop = FALSE], log = FALSE), 1 - p1[1L],
               tolerance = 1e-8)
})
