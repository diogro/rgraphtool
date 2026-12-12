# The search of the ranked minimizers: incremental description length changes
# against full recomputation, and the properties every fit must have.

ranked_tier_graph <- function(n_tier = 5L, size = 10L, seed = 7L) {
  set.seed(seed)
  n <- n_tier * size
  tier <- rep(seq_len(n_tier), each = size)
  p <- outer(tier, tier, function(a, b) ifelse(a == b, 0.6, ifelse(b > a, 0.15, 0.01)))
  diag(p) <- 0.03  # a few self-loops
  hit <- which(matrix(stats::runif(n * n), n, n) < p, arr.ind = TRUE)
  hit <- rbind(hit, hit[seq_len(8L), , drop = FALSE])  # and parallel edges
  list(graph = graph_add_edges(graph_create(n, directed = TRUE), hit), tier = tier)
}

ranked_variants <- expand.grid(distance = c(FALSE, TRUE), unique = c(FALSE, TRUE),
                               degree_corrected = c(FALSE, TRUE),
                               degree_prior = c("distributed", "uniform"),
                               stringsAsFactors = FALSE)

test_that("incremental moves, merges and rank changes match full recomputation", {
  tg <- ranked_tier_graph()
  g <- tg$graph
  n <- graph_num_vertices(g)
  for (i in seq_len(nrow(ranked_variants))) {
    v <- ranked_variants[i, ]
    set.seed(100L + i)
    b <- sample.int(9L, n, replace = TRUE)
    u <- if (v$unique) sample.int(9L) - 1 else sample.int(4L, 9L, replace = TRUE) - 1
    st <- ranked_block_state(g, blocks = b, u = u, distance = v$distance,
                             unique = v$unique, M = if (v$unique) NULL else 4L,
                             degree_corrected = v$degree_corrected,
                             degree_prior = v$degree_prior)
    # every step is a single-vertex move (some to an empty group), a merge of
    # two groups or, when ranks may repeat, a rank change
    errs <- rgraphtool:::cpp_ranked_check_moves(
      rgraphtool:::graph_pointer(g), st$blocks, st$u, st$distance, st$unique,
      as.numeric(st$M), st$degree_corrected, v$degree_prior == "distributed",
      600L, 1000
    )
    expect_lt(max(errs), 1e-9)
  }
})

test_that("ranked fits report the description length of the state they return", {
  tg <- ranked_tier_graph()
  g <- tg$graph
  n <- graph_num_vertices(g)
  ctl <- list(anneal_sweeps = 30)
  for (i in seq_len(nrow(ranked_variants))) {
    v <- ranked_variants[i, ]
    set.seed(200L + i)
    st <- minimize_ranked_blockmodel_dl(g, distance = v$distance, unique = v$unique,
                                        degree_corrected = v$degree_corrected,
                                        degree_prior = v$degree_prior, control = ctl)
    expect_equal(description_length(st), st$fit$description_length, tolerance = 1e-9)
    expect_equal(length(st$u), st$B)
    expect_true(all(st$u >= 0 & st$u < st$M))
    if (v$unique) expect_equal(anyDuplicated(st$u), 0L)
    if (v$distance && v$unique) expect_equal(st$u, seq_len(st$B) - 1)
    # the state can be rebuilt from its parts
    st2 <- ranked_block_state(g, blocks = st$blocks, u = st$u, distance = v$distance,
                              unique = v$unique, degree_corrected = v$degree_corrected,
                              degree_prior = v$degree_prior)
    expect_equal(ranked_description_length(st2), st$fit$description_length, tolerance = 1e-9)
  }

  set.seed(31L)
  nst <- minimize_nested_ranked_blockmodel_dl(g, control = ctl)
  expect_equal(description_length(nst), nst$fit$description_length, tolerance = 1e-9)
  set.seed(32L)
  nst <- minimize_nested_ranked_blockmodel_dl(g, distance = TRUE, unique = TRUE, control = ctl)
  expect_equal(description_length(nst), nst$fit$description_length, tolerance = 1e-9)
})

test_that("ranked search finds the planted order and never loses to its first stage", {
  tg <- ranked_tier_graph()
  g <- tg$graph
  planted <- ranked_block_state(g, blocks = tg$tier, u = seq_len(5L) - 1)

  set.seed(1L)
  ml <- minimize_ranked_blockmodel_dl(g, control = list(anneal_sweeps = 0))
  set.seed(1L)
  st <- minimize_ranked_blockmodel_dl(g)
  # same seed, same multilevel search: the annealing can only improve on it
  expect_lte(description_length(st), description_length(ml) + 1e-9)
  expect_lte(description_length(st), ranked_description_length(planted) + 1e-9)
  expect_gt(partition_overlap(block_membership(st), tg$tier, norm = TRUE), 0.9)
  expect_gt(abs(stats::cor(ranked_vertex_order(st), tg$tier)), 0.9)

  set.seed(1L)
  again <- minimize_ranked_blockmodel_dl(g)
  expect_identical(again$blocks, st$blocks)
  expect_identical(again$u, st$u)

  set.seed(2L)
  two <- minimize_ranked_blockmodel_dl(g, control = list(starts = 2, anneal_sweeps = 50))
  expect_equal(description_length(two), two$fit$description_length, tolerance = 1e-9)
})

test_that("ranked search respects B_min, B_max, M and refine", {
  tg <- ranked_tier_graph()
  g <- tg$graph
  ctl <- list(anneal_sweeps = 30)
  set.seed(3L)
  lo <- minimize_ranked_blockmodel_dl(g, B_max = 3L, control = ctl)
  expect_lte(lo$B, 3L)
  expect_equal(description_length(lo), lo$fit$description_length, tolerance = 1e-9)
  set.seed(4L)
  hi <- minimize_ranked_blockmodel_dl(g, B_min = 12L, control = ctl)
  expect_gte(hi$B, 12L)
  expect_equal(description_length(hi), hi$fit$description_length, tolerance = 1e-9)
  set.seed(5L)
  fix <- minimize_ranked_blockmodel_dl(g, B_min = 4L, B_max = 4L, unique = TRUE, control = ctl)
  expect_equal(fix$B, 4L)
  expect_equal(anyDuplicated(fix$u), 0L)

  # fewer positions than groups: ranks repeat and stay below M
  for (dist in c(FALSE, TRUE)) {
    set.seed(6L)
    few <- minimize_ranked_blockmodel_dl(g, M = 2L, distance = dist, B_min = 4L, control = ctl)
    expect_true(all(few$u %in% c(0, 1)))
    expect_equal(description_length(few), few$fit$description_length, tolerance = 1e-9)
  }

  set.seed(7L)
  raw <- minimize_ranked_blockmodel_dl(g, refine = FALSE, control = ctl)
  expect_equal(description_length(raw), raw$fit$description_length, tolerance = 1e-9)

  set.seed(8L)
  nlo <- minimize_nested_ranked_blockmodel_dl(g, B_max = 3L, control = ctl)
  expect_lte(nlo$B[1L], 3L)
})

test_that("ranked search handles degenerate graphs and rejects bad control", {
  g0 <- graph_create(6L, directed = TRUE)  # no edges
  set.seed(1L)
  st <- minimize_ranked_blockmodel_dl(g0)
  expect_equal(st$B, 1L)
  expect_equal(description_length(st), st$fit$description_length, tolerance = 1e-9)

  g1 <- graph_add_edges(graph_create(2L, directed = TRUE), rbind(c(1L, 2L), c(1L, 2L)))
  set.seed(1L)
  st <- minimize_ranked_blockmodel_dl(g1, distance = TRUE)
  expect_equal(description_length(st), st$fit$description_length, tolerance = 1e-9)

  tg <- ranked_tier_graph()
  expect_error(minimize_ranked_blockmodel_dl(tg$graph, control = list(sweeps = 3)),
               "unknown control")
  expect_error(minimize_ranked_blockmodel_dl(tg$graph, control = list(1)), "named list")
  expect_error(minimize_ranked_blockmodel_dl(tg$graph, control = list(r = 2)), "r must be")
  expect_error(minimize_nested_ranked_blockmodel_dl(tg$graph, control = list(beta_start = 0)),
               "must be positive")
})
