make_llr_graph <- function(seed = 1L, n1 = 6L, n2 = 8L, p = 0.35) {
  set.seed(seed)
  repeat {
    inc <- matrix(stats::rbinom(n1 * n2, 1L, p), n1, n2)
    if (all(rowSums(inc) > 0L) && all(colSums(inc) > 0L)) break
  }
  g <- bipartite_graph(inc, weight_mode = "binary")
  m <- graph_num_edges(g)
  graph_set_edge_property(g, "n", rep(4, m))
  graph_set_edge_property(g, "x", as.numeric(sample(1:4, m, replace = TRUE)))
  g
}

# every cross-type dyad with its (n, x): observed edges from the graph, the
# rest unrecorded with n = n_def
all_cross_dyads <- function(g, n_def) {
  type <- graph_vertex_property(g, "type")
  d <- as.matrix(expand.grid(u = which(!type), v = which(type)))
  el <- graph_edges(g)
  i <- match(paste(d[, 1L], d[, 2L]), paste(pmin(el[, 1L], el[, 2L]), pmax(el[, 1L], el[, 2L])))
  n <- ifelse(is.na(i), n_def, graph_edge_property(g, "n")[i])
  x <- ifelse(is.na(i), 0, graph_edge_property(g, "x")[i])
  list(dyads = d, n = n, x = x)
}

test_that("llr state reproduces the measured state with fixed error rates", {
  g <- make_llr_graph()
  type <- graph_vertex_property(g, "type")
  lp <- log(0.6); lq <- log(1e-3); n_def <- 4L
  dd <- all_cross_dyads(g, n_def)
  ra <- (dd$n - dd$x) * lp + dd$x * log1p(-exp(lp))
  rb <- dd$x * lq + (dd$n - dd$x) * log1p(-exp(lq))
  b0 <- ifelse(type, 3L, 1L) + (seq_along(type) %% 2L)
  for (nest in c(FALSE, TRUE)) {
    st_m <- measured_block_state(g, n = "n", x = "x", n_default = n_def, x_default = 0L,
                                 lp = lp, lq = lq, type = "type", nested = nest, blocks = b0)
    st_l <- llr_block_state(g, dd$dyads, ra - rb,
                            log_lik_const = sum(lchoose(dd$n, dd$x)) + sum(rb),
                            type = "type", nested = nest, blocks = b0)
    expect_equal(uncertain_description_length(st_l),
                 uncertain_description_length(st_m), tolerance = 1e-10)
    expect_equal(uncertain_description_length(st_l, sbm = FALSE),
                 uncertain_description_length(st_m, sbm = FALSE), tolerance = 1e-10)

    set.seed(2)
    errs <- rgraphtool:::cpp_uncertain_check_moves(
      st_l$model_code, st_l$n_vertices, st_l$directed, st_l$self_loops,
      st_l$obs_edges, st_l$obs_v1, st_l$obs_v2, st_l$def1, st_l$def2, st_l$hparams,
      st_l$lp, st_l$lq, st_l$latent_edges, st_l$latent_weights, st_l$bs,
      st_l$degree_corrected, st_l$dist, 200L, Inf, st_l$vtype
    )
    expect_lt(max(errs), 1e-9)
  }
})

test_that("llr state: unlisted dyads default to impossible, ratios can be replaced", {
  g <- make_llr_graph(seed = 3L)
  type <- graph_vertex_property(g, "type")
  dd <- all_cross_dyads(g, 3L)
  # list only half of the unrecorded dyads; the others may never be edges
  rec <- dd$x > 0
  keep <- rec | (seq_along(rec) %% 2L == 0L)
  llr <- ifelse(rec, 8, -0.5)[keep]
  st <- llr_block_state(g, dd$dyads[keep, ], llr, type = "type", nested = FALSE)
  set.seed(4)
  rec_net <- reconstruct_network(st, nsamples = 60L, burnin = 60L)
  listed <- paste(dd$dyads[keep, 1L], dd$dyads[keep, 2L])
  got <- paste(pmin(rec_net$edges$from, rec_net$edges$to), pmax(rec_net$edges$from, rec_net$edges$to))
  expect_true(all(got %in% listed))
  expect_true(all(type[rec_net$edges$from] != type[rec_net$edges$to]))

  st2 <- set_dyad_llr(rec_net$state, llr + 1)
  expect_equal(st2$obs_v1, llr + 1)
  expect_identical(st2$latent_edges, rec_net$state$latent_edges)
  expect_error(set_dyad_llr(st, ifelse(rec, -Inf, 0)[keep]), "latent edges have llr = -Inf")
  expect_error(set_dyad_llr(measured_block_state(g), 1), "llr_block_state")
  expect_error(llr_block_state(g, dd$dyads, 1), "one value per row")
})
