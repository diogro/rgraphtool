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
