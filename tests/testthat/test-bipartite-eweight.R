# Edge multiplicities (eweight) must give exactly the model of the expanded
# multigraph, where an edge of multiplicity m is m parallel edges.

count_matrix <- function(seed, n1 = 30, n2 = 20) {
  set.seed(seed)
  rate <- outer(rep(c(3, 0.2), length.out = n1), rep(c(0.2, 2), length.out = n2))
  M <- matrix(rpois(n1 * n2, rate), n1, n2)
  M[1, ] <- M[1, ] + 1L  # no empty rows or columns
  M[, 1] <- M[, 1] + 1L
  M
}

test_that("eweight description lengths equal those of the expanded multigraph", {
  M <- count_matrix(31)
  g_multi <- bipartite_graph(M, weight_mode = "multigraph")
  g_count <- bipartite_graph(M, weight_mode = "count")
  expect_equal(graph_num_edges(g_multi), sum(M))
  expect_equal(graph_num_edges(g_count), sum(M > 0))
  type <- graph_vertex_property(g_multi, "type")

  set.seed(5)
  blocks <- ifelse(type, sample(4:6, length(type), TRUE), sample(1:3, length(type), TRUE))
  for (dc in c(TRUE, FALSE)) {
    for (prior in c("distributed", "uniform")) {
      for (ep in c("bipartite", "unipartite")) {
        a <- bipartite_block_state(g_multi, blocks = blocks, degree_corrected = dc,
                                   degree_prior = prior, edge_prior = ep)
        b <- bipartite_block_state(g_count, blocks = blocks, degree_corrected = dc,
                                   degree_prior = prior, edge_prior = ep,
                                   eweight = "count")
        expect_equal(bipartite_description_length(b), bipartite_description_length(a),
                     tolerance = 1e-12)
      }
    }
  }

  lev <- list(blocks, c(1L, 1L, 2L, 3L, 3L, 4L), c(1L, 1L, 2L, 2L), c(1L, 2L))
  na <- nested_bipartite_block_state(g_multi, levels = lev)
  nb <- nested_bipartite_block_state(g_count, levels = lev, eweight = "count")
  expect_equal(nb$level_entropies, na$level_entropies, tolerance = 1e-12)
  expect_equal(nested_bipartite_description_length(nb),
               nested_bipartite_description_length(na), tolerance = 1e-12)

  expect_equal(bipartite_edge_counts(nb), bipartite_edge_counts(na))
  expect_equal(sum(bipartite_edge_counts(nb)), sum(M))
})

test_that("eweight fits and MCMC match the expanded multigraph", {
  M <- count_matrix(32)
  set.seed(1)
  fa <- minimize_bipartite_blockmodel_dl(M, weight_mode = "multigraph", nruns = 2L)
  set.seed(1)
  fb <- minimize_bipartite_blockmodel_dl(M, weight_mode = "count", nruns = 2L)
  expect_identical(fb$blocks, fa$blocks)
  expect_equal(fb$fit$description_length, fa$fit$description_length, tolerance = 1e-12)
  expect_identical(fb$eweight, graph_edge_property(fb$graph, "count"))

  set.seed(2)
  sa <- mcmc_sweep(fa, niter = 5L)
  set.seed(2)
  sb <- mcmc_sweep(fb, niter = 5L)
  expect_identical(sb$state$blocks, sa$state$blocks)
  expect_identical(sb$state$eweight, fb$eweight)

  set.seed(3)
  na <- minimize_nested_bipartite_blockmodel_dl(M, weight_mode = "multigraph")
  set.seed(3)
  nb <- minimize_nested_bipartite_blockmodel_dl(M, weight_mode = "count")
  expect_identical(nb$levels, na$levels)
  expect_equal(nb$description_length, na$description_length, tolerance = 1e-12)
})

test_that("incremental moves agree with full entropies under eweight", {
  M <- count_matrix(33)
  g <- bipartite_graph(M, weight_mode = "count")
  type <- as.integer(graph_vertex_property(g, "type"))
  set.seed(9)
  b <- ifelse(type == 1L, sample(4:6, length(type), TRUE), sample(1:3, length(type), TRUE))
  ew <- graph_edge_property(g, "count")
  for (dc in c(TRUE, FALSE)) {
    for (bp in c(TRUE, FALSE)) {
      diffs <- rgraphtool:::cpp_bipartite_check_moves(
        g$pointer, type, b, dc, TRUE, bp,
        matrix(0, 0, 0), character(0), list(), ew, 200L, 1000
      )
      expect_lt(max(abs(diffs)), 1e-9)
    }
  }
})

test_that("zero multiplicities remove edges and vectors equal property names", {
  M <- count_matrix(34, 8, 6)
  g <- bipartite_graph(M, weight_mode = "count")
  ew <- graph_edge_property(g, "count")
  type <- graph_vertex_property(g, "type")
  b <- ifelse(type, 3L, 1L)
  b[2] <- 2L

  by_name <- bipartite_block_state(g, blocks = b, eweight = "count")
  by_vec <- bipartite_block_state(g, blocks = b, eweight = ew)
  expect_identical(bipartite_description_length(by_vec),
                   bipartite_description_length(by_name))

  drop <- which(ew > 1)[1]
  ew0 <- ew
  ew0[drop] <- 0
  M0 <- M
  el <- graph_edges(g)
  M0[el[drop, 1], el[drop, 2] - nrow(M)] <- 0
  ref <- bipartite_block_state(bipartite_graph(M0, weight_mode = "multigraph"), blocks = b)
  got <- bipartite_block_state(g, blocks = b, eweight = ew0)
  expect_equal(bipartite_description_length(got), bipartite_description_length(ref),
               tolerance = 1e-12)
})

test_that("large counts beyond the lookup tables stay exact", {
  skip_on_cran()
  # About 2.7 million units of count, more than the 2^21-entry tables.
  M <- count_matrix(35, 6, 5) * 40000L
  g_multi <- bipartite_graph(M, weight_mode = "multigraph")
  g_count <- bipartite_graph(M, weight_mode = "count")
  expect_gt(sum(M), 2^21)
  type <- graph_vertex_property(g_multi, "type")
  b <- ifelse(type, rep(c(3L, 4L), length.out = length(type)),
              rep(c(1L, 2L), length.out = length(type)))
  a <- bipartite_block_state(g_multi, blocks = b)
  c <- bipartite_block_state(g_count, blocks = b, eweight = "count")
  expect_equal(bipartite_description_length(c), bipartite_description_length(a),
               tolerance = 1e-12)
})

test_that("eweight inputs are validated", {
  M <- count_matrix(36, 6, 5)
  g <- bipartite_graph(M, weight_mode = "count")
  ne <- graph_num_edges(g)
  expect_error(bipartite_block_state(g, eweight = rep(1, ne - 1)), "one value per edge")
  expect_error(bipartite_block_state(g, eweight = c(-1, rep(1, ne - 1))), "non-negative integers")
  expect_error(bipartite_block_state(g, eweight = c(1.5, rep(1, ne - 1))), "non-negative integers")
  expect_error(bipartite_block_state(g, eweight = "nope"), "does not exist")
  expect_error(bipartite_block_state(g, eweight = "count", weights = "count",
                                     types = "discrete-poisson"),
               "cannot be combined")
  expect_error(bipartite_graph(M + 0.5, weight_mode = "count"), "non-negative integer")
  expect_error(bipartite_graph(M, weight_mode = "count", covariates = list(z = M)),
               "covariates cannot be combined")
})
