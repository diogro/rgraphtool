make_bip_measured <- function(seed = 1L, n1 = 6L, n2 = 8L, p = 0.35) {
  set.seed(seed)
  repeat {
    inc <- matrix(stats::rbinom(n1 * n2, 1L, p), n1, n2)
    if (all(rowSums(inc) > 0L) && all(colSums(inc) > 0L)) break
  }
  g <- bipartite_graph(inc, weight_mode = "binary")
  m <- graph_num_edges(g)
  graph_set_edge_property(g, "n", rep(3, m))
  graph_set_edge_property(g, "x", as.numeric(sample(1:3, m, replace = TRUE)))
  graph_set_edge_property(g, "q", stats::runif(m, 0.3, 0.9))
  g
}

test_that("bipartite prior matches the bipartite SBM description length", {
  g <- make_bip_measured()
  type <- graph_vertex_property(g, "type")
  n1 <- sum(!type)
  b0 <- c(rep(1:2, length.out = n1), 2L + rep(1:3, length.out = sum(type)))

  for (dp in c("distributed", "uniform")) {
    st <- measured_block_state(g, n = "n", x = "x", n_default = 3L, x_default = 0L,
                               nested = FALSE, blocks = b0, type = "type",
                               degree_prior = dp)
    ref <- bipartite_block_state(g, blocks = b0, degree_prior = dp)
    expect_equal(uncertain_description_length(st, breakdown = TRUE)$sbm,
                 bipartite_description_length(ref), tolerance = 1e-10)

    # two-level hierarchy: level-1 groups 1..2 (plants) -> 1, 3..5 (bees) -> 2..3
    b1 <- c(1L, 1L, 2L, 2L, 3L)
    st_n <- measured_block_state(g, n = "n", x = "x", n_default = 3L, x_default = 0L,
                                 nested = TRUE, blocks = list(b0, b1), type = "type",
                                 degree_prior = dp)
    ref_n <- nested_bipartite_block_state(g, levels = list(b0, b1), degree_prior = dp)
    expect_equal(uncertain_description_length(st_n, breakdown = TRUE)$sbm,
                 nested_bipartite_description_length(ref_n), tolerance = 1e-10)
  }
})

test_that("bipartite measurement likelihood only counts cross-type dyads", {
  g <- make_bip_measured(seed = 2L)
  type <- graph_vertex_property(g, "type")
  n_def <- 3L; x_def <- 1L
  st <- measured_block_state(g, n = "n", x = "x", n_default = n_def, x_default = x_def,
                             nested = FALSE, type = "type")
  nv <- graph_edge_property(g, "n"); xv <- graph_edge_property(g, "x")
  M <- sum(!type) * sum(type)
  n_unobs <- M - length(nv)
  # latent graph = observed edges, so the positives are exactly the observed dyads
  N_meas <- sum(nv) + n_unobs * n_def
  X_meas <- sum(xv) + n_unobs * x_def
  M_pos <- sum(nv); T_pos <- sum(xv)
  expected <- -(sum(lchoose(nv, xv)) + n_unobs * lchoose(n_def, x_def) +
                  lbeta(M_pos - T_pos + 1, T_pos + 1) - lbeta(1, 1) +
                  lbeta(X_meas - T_pos + 1, N_meas - X_meas - (M_pos - T_pos) + 1) - lbeta(1, 1))
  expect_equal(uncertain_description_length(st, sbm = FALSE), expected, tolerance = 1e-10)
})

test_that("bipartite uncertain states have exact incremental entropy changes", {
  g <- make_bip_measured(seed = 3L)
  type <- graph_vertex_property(g, "type")
  b0 <- ifelse(type, 3L, 1L) + (seq_along(type) %% 2L)
  for (nest in c(FALSE, TRUE)) {
    states <- list(
      measured_block_state(g, n = "n", x = "x", n_default = 2L, x_default = 0L,
                           nested = nest, blocks = b0, type = "type"),
      mixed_measured_block_state(g, n = "n", x = "x", n_default = 2L, x_default = 0L,
                                 nested = nest, blocks = b0, type = "type"),
      uncertain_block_state(g, q = "q", q_default = 0.05, nested = nest,
                            blocks = b0, type = "type")
    )
    for (st in states) {
      set.seed(11)
      errs <- rgraphtool:::cpp_uncertain_check_moves(
        st$model_code, st$n_vertices, st$directed, st$self_loops,
        st$obs_edges, st$obs_v1, st$obs_v2, st$def1, st$def2, st$hparams,
        st$lp, st$lq, st$latent_edges, st$latent_weights, st$bs,
        st$degree_corrected, st$dist, 200L, Inf, st$vtype
      )
      expect_lt(max(errs), 1e-9)
    }
  }
})

test_that("bipartite reconstruction never proposes same-type edges or mixed groups", {
  g <- make_bip_measured(seed = 4L, n1 = 7L, n2 = 9L)
  type <- graph_vertex_property(g, "type")
  for (nest in c(FALSE, TRUE)) {
    st <- measured_block_state(g, n = "n", x = "x", n_default = 3L, x_default = 0L,
                               nested = nest, type = "type")
    set.seed(5)
    rec <- reconstruct_network(st, nsamples = 40L, burnin = 40L,
                               collect_partitions = TRUE)
    expect_true(all(type[rec$edges$from] != type[rec$edges$to]))
    for (p in rec$partitions) {
      b <- p[[1L]]
      expect_true(all(tapply(type, b, function(x) length(unique(x))) == 1L))
    }
    lat <- rec$state$latent_edges
    expect_true(all(type[lat[, 1L]] != type[lat[, 2L]]))
  }

  st <- measured_block_state(g, n = "n", x = "x", nested = FALSE, type = "type")
  plants <- which(!type)
  expect_equal(edge_probabilities(st, matrix(plants[1:2], 1L), log = FALSE), 0)
})

test_that("bipartite uncertain states validate their inputs", {
  g <- make_bip_measured(seed = 6L)
  type <- graph_vertex_property(g, "type")
  expect_error(measured_block_state(g, type = "type", self_loops = TRUE), "self_loops")
  mixed <- rep(1L, length(type))
  expect_error(measured_block_state(g, type = "type", nested = FALSE, blocks = mixed),
               "different bipartite types")
  g2 <- graph_create(4L, directed = FALSE)
  graph_add_edges(g2, matrix(c(1L, 2L, 1L, 3L), ncol = 2L, byrow = TRUE))
  expect_error(measured_block_state(g2, type = c(FALSE, FALSE, TRUE, TRUE)), "not bipartite")

  # untyped states are unchanged and carry no vtype
  st <- measured_block_state(g, n = "n", x = "x")
  expect_identical(st$vtype, integer(0))
})

test_that("mixed measured state with a fixed false-positive rate", {
  g <- make_bip_measured(seed = 7L)
  type <- graph_vertex_property(g, "type")
  lq <- log(1e-3); a <- 0.7; b <- 1.8
  n_def <- 3L
  st <- mixed_measured_block_state(g, n = "n", x = "x", n_default = n_def, x_default = 0L,
                                   fn_params = list(alpha = a, beta = b),
                                   lq = lq, nested = FALSE, type = "type")
  # latent graph = observed edges: edges use the Beta-integrated missed-edge
  # term, every other cross-type dyad the fixed spurious-rate term
  nv <- graph_edge_property(g, "n"); xv <- graph_edge_property(g, "x")
  n_unobs <- sum(!type) * sum(type) - length(nv)
  ra <- lbeta(nv - xv + a, xv + b) - lbeta(a, b)
  rb_unobs <- n_def * log1p(-exp(lq))
  expect_equal(uncertain_description_length(st, sbm = FALSE),
               -(sum(ra) + n_unobs * rb_unobs), tolerance = 1e-10)

  set.seed(3)
  errs <- rgraphtool:::cpp_uncertain_check_moves(
    st$model_code, st$n_vertices, st$directed, st$self_loops,
    st$obs_edges, st$obs_v1, st$obs_v2, st$def1, st$def2, st$hparams,
    st$lp, st$lq, st$latent_edges, st$latent_weights, st$bs,
    st$degree_corrected, st$dist, 200L, Inf, st$vtype
  )
  expect_lt(max(errs), 1e-9)

  set.seed(4)
  rec <- reconstruct_network(st, nsamples = 50L, burnin = 50L, ph = 0.5)
  expect_equal(dim(rec$h_samples), c(50L, 4L))
  expect_true(all(rec$h_samples[, "mu"] == 1) && all(rec$h_samples[, "nu"] == 1))
  expect_gt(length(unique(rec$h_samples[, "alpha"])), 1L)
  expect_true(all(type[rec$edges$from] != type[rec$edges$to]))

  expect_error(mixed_measured_block_state(g, lq = 0.5), "lq must be")
})
