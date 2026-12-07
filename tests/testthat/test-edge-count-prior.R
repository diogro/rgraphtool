# Priors for the number of edges of the reconstruction states
# (set_edge_count_prior()). Reference values from graph-tool 4.2:
# tools/reference/parity42/edge_count_prior.py.

ec_graph <- function(directed = FALSE) {
  g <- graph_create(7L, directed = directed)
  graph_add_edges(g, rbind(c(1, 2), c(2, 3), c(3, 1), c(4, 5), c(5, 6), c(6, 4), c(3, 4)),
                  properties = list(n = c(3, 3, 2, 4, 3, 2, 1), x = c(3, 2, 2, 4, 3, 1, 1),
                                    q = c(0.95, 0.85, 0.90, 0.99, 0.80, 0.70, 0.40)))
  g
}
ec_b <- c(1L, 1L, 1L, 2L, 2L, 2L, 3L)
ec_bs <- list(ec_b, c(1L, 1L, 2L), c(1L, 1L))
ec_measured <- function(directed, nested) {
  measured_block_state(ec_graph(directed), n = "n", x = "x", n_default = 2L, x_default = 0L,
                       fn_params = list(alpha = 1.5, beta = 2.5), fp_params = list(mu = 1.2, nu = 3.0),
                       nested = nested, blocks = if (nested) ec_bs else ec_b,
                       degree_corrected = TRUE, self_loops = FALSE)
}

test_that("the edge-count priors match graph-tool 4.2", {
  # undirected, flat: kind, entropy, log-probabilities of the edges (1, 4) and (3, 4)
  ref <- list(
    none = c(34.163534261, -5.209275633, -1.686412664),
    uniform = c(37.254576714, -5.209275713, -1.686412667),
    zipf = c(38.440200380, -5.451743860, -1.915663886),
    "log-star" = c(38.854755030, -5.449539913, -1.924779927),
    poisson = c(38.774660499, -6.443433080, -2.661107379),
    geometric = c(37.580216824, -5.260885921, -1.729000156)
  )
  st <- ec_measured(FALSE, FALSE)
  for (kind in names(ref)) {
    s <- set_edge_count_prior(st, kind, aE = 2.5)
    expect_equal(uncertain_description_length(s), ref[[kind]][1], tolerance = 1e-9)
    p <- edge_probabilities(s, rbind(c(1L, 4L), c(3L, 4L)), log = TRUE)
    expect_equal(as.numeric(p), ref[[kind]][2:3], tolerance = 1e-7)
  }
  # directed, nested
  st <- ec_measured(TRUE, TRUE)
  expect_equal(uncertain_description_length(set_edge_count_prior(st, "log-star")),
               49.193189823, tolerance = 1e-9)
  expect_equal(uncertain_description_length(set_edge_count_prior(st, "poisson", aE = 2.5)),
               49.113095292, tolerance = 1e-9)
  expect_equal(uncertain_description_length(set_edge_count_prior(st, "geometric")),
               48.427882651, tolerance = 1e-9)
})

test_that("the priors have the documented form and the state keeps its default", {
  st <- ec_measured(FALSE, FALSE)
  S0 <- uncertain_description_length(st)
  E <- 7; T <- 21
  d <- function(...) uncertain_description_length(set_edge_count_prior(st, ...)) - S0
  expect_equal(d("none"), 0)
  expect_equal(d("uniform"), log(T + 1), tolerance = 1e-12)
  expect_equal(d("zipf"), log(E + 1) + log(E + 2), tolerance = 1e-12)
  expect_equal(d("poisson", aE = 3), -dpois(E, 3, log = TRUE), tolerance = 1e-12)
  expect_equal(d("geometric"), -dgeom(E, 1 / (T + 1), log = TRUE), tolerance = 1e-12)
  expect_equal(d("beta-binomial"), d("uniform"), tolerance = 1e-12)
  a <- 1.5; b <- 6
  expect_equal(d("beta-binomial", connectance = c(a, b)),
               -(lchoose(T, E) + lbeta(E + a, T - E + b) - lbeta(a, b)), tolerance = 1e-12)
  # the sum over all numbers of edges is one
  ls <- function(E) lchoose(T, E) + lbeta(E + a, T - E + b) - lbeta(a, b)
  expect_equal(sum(exp(ls(0:T))), 1, tolerance = 1e-12)

  # the breakdown counts the prior with the measurement, with or without the SBM
  s <- set_edge_count_prior(st, "zipf")
  expect_equal(uncertain_description_length(s, sbm = FALSE) -
                 uncertain_description_length(st, sbm = FALSE), log(8) + log(9), tolerance = 1e-12)
  # NULL restores the default, and density = TRUE takes precedence
  expect_equal(uncertain_description_length(set_edge_count_prior(s, NULL)), S0)
  expect_equal(uncertain_description_length(s, density = TRUE, aE = 2),
               uncertain_description_length(st, density = TRUE, aE = 2))

  # bipartite states count the pairs of vertices of different types
  inc <- rbind(c(1, 1), c(0, 1), c(1, 0))
  gb <- bipartite_graph(inc, weight_mode = "binary")
  sb <- llr_block_state(gb, graph_edges(gb), rep(2, graph_num_edges(gb)), type = "type",
                        nested = FALSE)
  expect_equal(uncertain_description_length(set_edge_count_prior(sb, "uniform")) -
                 uncertain_description_length(sb), log(3 * 2 + 1), tolerance = 1e-12)

  expect_error(set_edge_count_prior(list(), "zipf"), "reconstruction state")
  expect_error(set_edge_count_prior(st, "zipff"))
  expect_error(set_edge_count_prior(st, "poisson", aE = -1), "aE")
  expect_error(set_edge_count_prior(st, "beta-binomial", connectance = 1), "connectance")
})

test_that("edge moves under every prior match the full recomputation", {
  for (dir in c(FALSE, TRUE)) {
    g <- ec_graph(dir)
    for (nest in c(FALSE, TRUE)) {
      bl <- if (nest) ec_bs else ec_b
      states <- list(
        measured_block_state(g, n = "n", x = "x", n_default = 2L, x_default = 0L, nested = nest, blocks = bl),
        uncertain_block_state(g, q = "q", q_default = 0.05, nested = nest, blocks = bl),
        latent_multigraph_block_state(g, nested = nest, blocks = bl)
      )
      for (st in states) {
        for (kind in c("uniform", "zipf", "log-star", "poisson", "geometric", "beta-binomial")) {
          # the latent multigraph can hold more edges than vertex pairs
          if (st$model == "latent_multigraph" && kind %in% c("uniform", "beta-binomial")) next
          s <- set_edge_count_prior(st, kind, aE = 4, connectance = c(2, 5))
          errs <- rgraphtool:::cpp_uncertain_check_moves(
            s$model_code, s$n_vertices, s$directed, s$self_loops,
            s$obs_edges, s$obs_v1, s$obs_v2, s$def1, s$def2, s$hparams,
            s$lp, s$lq, s$latent_edges, s$latent_weights, s$bs,
            s$degree_corrected, s$dist, 50L, Inf, integer(0),
            edge_prior = rgraphtool:::.edge_count_vec(s$edge_count_prior)
          )
          expect_lt(max(errs), 1e-10)
        }
      }
    }
  }
})

test_that("the sampler uses the prior: a strong Poisson prior sets the number of edges", {
  set.seed(11)
  st <- uncertain_block_state(ec_graph(FALSE), q = "q", q_default = 0.3, nested = FALSE, blocks = ec_b)
  n_edges <- function(s) {
    r <- reconstruct_network(s, nsamples = 300L, burnin = 200L)
    sum(r$state$latent_weights)
  }
  few <- n_edges(set_edge_count_prior(st, "poisson", aE = 0.01))
  many <- n_edges(set_edge_count_prior(st, "poisson", aE = 15))
  expect_lt(few, many)
  expect_lte(few, 5)
})

test_that("dynamics states take the prior, with the geometric one as default", {
  set.seed(5)
  s <- matrix(sample(c(-1, 1), 6 * 40, replace = TRUE), nrow = 6L)
  g <- graph_create(6L, directed = FALSE)
  graph_add_edges(g, rbind(c(1, 2), c(2, 3), c(4, 5)), properties = list(w = c(0.5, -0.4, 0.3)))
  st <- pseudo_ising_block_state(s, graph = g, x = "w", nested = FALSE)
  S0 <- dynamics_description_length(st)
  E <- 3; T <- 15
  d <- function(...) dynamics_description_length(set_edge_count_prior(st, ...)) - S0
  expect_equal(d("geometric"), 0, tolerance = 1e-12)
  geo <- -dgeom(E, 1 / (T + 1), log = TRUE)
  expect_equal(d("none"), -geo, tolerance = 1e-10)
  expect_equal(d("zipf"), log(4) + log(5) - geo, tolerance = 1e-10)
  expect_equal(d("uniform"), log(T + 1) - geo, tolerance = 1e-10)
  expect_equal(dynamics_description_length(set_edge_count_prior(set_edge_count_prior(st, "zipf"), NULL)), S0)

  sz <- set_edge_count_prior(st, "zipf")
  opts <- sz$default_prior
  errs <- rgraphtool:::cpp_dynamics_check_moves(
    sz$model_code, sz$n_vertices, sz$directed, sz$self_loops,
    sz$s_list, sz$f_mat, sz$has_zero, sz$exposed,
    sz$positive, sz$pslack, sz$x_range[1L], sz$x_range[2L],
    sz$tmin, sz$tmax, sz$edges, sz$x, sz$theta, sz$bs,
    sz$degree_corrected, sz$dist, opts, 30L, Inf
  )
  expect_lt(max(errs), 1e-10)
})
