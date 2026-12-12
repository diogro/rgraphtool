# Merge, split and merge-split moves of the overlap samplers against exact
# enumeration. The state is the partition of the half-edges (and, in a nested
# state, the partition of its groups), so graphs of two or three edges can be
# enumerated.

.oms_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.oms_canon <- function(b) paste(match(b, unique(b)), collapse = "")

# Samples a flat overlap state and compares with the enumerated posterior.
# Returns the total variation distance, the accepted merge-split moves, the
# largest gap between the reported entropy and the description length of the
# returned state, and the number of samples outside [B_min, B_max].
.oms_flat <- function(e, n, directed, nsamp, seed, multiflip, degree_corrected = TRUE,
                      degree_prior = "distributed", gen_overlap = TRUE, beta = 1,
                      B_min = 1L, B_max = Inf, c = 0.5) {
  g <- graph_add_edges(graph_create(n, directed = directed), e)
  E <- nrow(e)
  mk <- function(h) overlap_block_state(
    g, half_edges = matrix(as.integer(h), E, 2L), degree_corrected = degree_corrected,
    degree_prior = degree_prior, gen_overlap = gen_overlap
  )
  parts <- .oms_partitions(2L * E)
  nB <- vapply(parts, max, 1L)
  S <- vapply(parts, function(h) overlap_description_length(mk(h)), numeric(1))
  p <- exp(-beta * (S - min(S))) * (nB >= B_min & nB <= B_max)
  p <- p / sum(p)
  names(p) <- vapply(parts, .oms_canon, "")
  names(S) <- names(p)
  set.seed(seed)
  st <- mk(rep(seq_len(B_min), length.out = 2L * E))
  ks <- character(nsamp)
  acc <- c(split = 0, merge = 0, mergesplit = 0)
  gap <- 0
  for (i in seq_len(nsamp)) {
    r <- overlap_mcmc_sweep(st, beta = beta, niter = 2L, c = c, d = 0.3, B_min = B_min,
                            B_max = B_max, multiflip = multiflip)
    st <- r$state
    acc <- acc + r$multiflip_accepted
    ks[i] <- .oms_canon(as.integer(st$half_edges))
    if (i %% 20L == 0L) gap <- max(gap, abs(S[[ks[i]]] - r$entropy))
  }
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / nsamp
  list(tv = 0.5 * sum(abs(emp - p)), accepted = acc, gap = gap,
       outside = sum(!ks %in% names(p)[p > 0]))
}

# The same for a nested overlap state of `levels` levels above the half-edges.
.oms_nested <- function(e, n, directed, nsamp, seed, multiflip, degree_corrected = TRUE,
                        levels = 1L) {
  g <- graph_add_edges(graph_create(n, directed = directed), e)
  E <- nrow(e)
  mk <- function(h, up) nested_overlap_block_state(
    g, half_edges = matrix(as.integer(h), E, 2L), upper_levels = up,
    degree_corrected = degree_corrected
  )
  # the hierarchy as the partition of the half-edges at every level
  key <- function(st) {
    lab <- as.integer(st$half_edges)
    out <- .oms_canon(lab)
    for (b in st$upper_levels) {
      lab <- b[lab]
      out <- paste(out, .oms_canon(lab), sep = "|")
    }
    out
  }
  H <- lapply(.oms_partitions(2L * E), function(h) list(h, list()))
  for (l in seq_len(levels)) {
    H <- unlist(lapply(H, function(x) {
      top <- if (l == 1L) max(x[[1]]) else max(x[[2]][[l - 1L]])
      lapply(.oms_partitions(top), function(b) list(x[[1]], c(x[[2]], list(b))))
    }), recursive = FALSE)
  }
  S <- vapply(H, function(x) nested_overlap_description_length(mk(x[[1]], x[[2]])), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, function(x) key(mk(x[[1]], x[[2]])), "")
  stopifnot(!anyDuplicated(names(p)))
  set.seed(seed)
  st <- mk(rep(1L, 2L * E), rep(list(1L), levels))
  ks <- character(nsamp)
  acc <- c(split = 0, merge = 0, mergesplit = 0)
  gap <- 0
  for (i in seq_len(nsamp)) {
    r <- overlap_mcmc_sweep(st, niter = 2L, d = 0.3, multiflip = multiflip)
    st <- r$state
    acc <- acc + r$multiflip_accepted
    ks[i] <- key(st)
    if (i %% 20L == 0L) gap <- max(gap, abs(nested_overlap_description_length(st) - r$entropy))
  }
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / nsamp
  list(tv = 0.5 * sum(abs(emp - p)), accepted = acc, gap = gap,
       outside = sum(!ks %in% names(p)))
}

.oms_expect <- function(r, tv_max, multiflip) {
  expect_lt(r$tv, tv_max)
  expect_equal(r$outside, 0)
  expect_lt(r$gap, 1e-8)
  if (multiflip) {
    expect_true(all(r$accepted > 0))
  } else {
    expect_true(all(r$accepted == 0))
  }
}

# At 40,000 samples the total variation distances are 0.002 to 0.02, with and
# without the moves, and halve when four seeds are pooled. The bounds below
# are for the few thousand samples a test can afford (noise up to 0.03 with
# the moves and 0.04 without); the errors these tests are for gave 0.04 to
# 0.3 at any number of samples.
#
# Single moves alone mix slowly between one group and several in a nested
# state, which is not a bias. On the triangle (degree-corrected, two levels,
# 2471 states, one group has probability 0.904) 40,000 samples two sweeps
# apart cross that boundary about 50 times, and the distance was 0.095,
# 0.025 and 0.025 on three seeds, with the share of one group at 0.81, 0.88
# and 0.93. With 16 sweeps between samples it was 0.012 to 0.020, with 64
# sweeps 0.005 to 0.012, and 0.0024 for four seeds pooled. The sampler of
# 0.9.0 does the same (0.057, 0.042, 0.016 at two sweeps). With the moves the
# distance is 0.006 to 0.009 at two sweeps. Every state can be reached by
# single moves. The nested tests here use the path, which mixes fast.
test_that("flat overlap MCMC with merge-split moves samples the exact posterior", {
  path <- rbind(c(1, 2), c(2, 3))
  loop <- rbind(c(1, 1), c(1, 2))
  for (mf in c(TRUE, FALSE)) {
    # undirected, with and without degree correction; a self-loop
    .oms_expect(.oms_flat(path, 3L, FALSE, 3000L, 1L, mf), 0.05, mf)
    .oms_expect(.oms_flat(loop, 2L, FALSE, 3000L, 2L, mf, degree_corrected = FALSE), 0.05, mf)
    # directed, both degree priors
    .oms_expect(.oms_flat(path, 3L, TRUE, 3000L, 3L, mf, degree_prior = "uniform"), 0.05, mf)
    .oms_expect(.oms_flat(path, 3L, TRUE, 3000L, 4L, mf, degree_corrected = FALSE,
                          gen_overlap = FALSE), 0.05, mf)
  }
})

test_that("flat overlap merge-split moves are exact with parallel edges, at beta != 1", {
  # two parallel edges and a third: 6 half-edges, 203 partitions
  multi <- rbind(c(1, 2), c(1, 2), c(2, 3))
  .oms_expect(.oms_flat(multi, 3L, FALSE, 5000L, 5L, TRUE), 0.05, TRUE)
  path <- rbind(c(1, 2), c(2, 3))
  .oms_expect(.oms_flat(path, 3L, FALSE, 3000L, 6L, TRUE, beta = 0.5), 0.05, TRUE)
  .oms_expect(.oms_flat(path, 3L, TRUE, 3000L, 7L, TRUE, beta = 2), 0.05, TRUE)
})

test_that("flat overlap merge-split moves respect B_min and B_max, and any c", {
  path <- rbind(c(1, 2), c(2, 3))
  # the number of groups stays within the bounds, which are part of the target
  .oms_expect(.oms_flat(path, 3L, FALSE, 3000L, 8L, TRUE, B_min = 2L, B_max = 3), 0.05, TRUE)
  # merge partners through the edges only (c = 0) and uniform (c = Inf)
  .oms_expect(.oms_flat(path, 3L, FALSE, 3000L, 9L, TRUE, c = 0), 0.05, TRUE)
  .oms_expect(.oms_flat(path, 3L, FALSE, 3000L, 10L, TRUE, c = Inf), 0.05, TRUE)
})

test_that("nested overlap MCMC with merge-split moves samples the exact posterior", {
  path <- rbind(c(1, 2), c(2, 3))
  for (mf in c(TRUE, FALSE)) {
    .oms_expect(.oms_nested(path, 3L, FALSE, 3000L, 1L, mf, degree_corrected = FALSE), 0.05, mf)
    .oms_expect(.oms_nested(path, 3L, TRUE, 3000L, 2L, mf), 0.05, mf)
  }
  # three levels: groups of groups are merged and split under a parent
  .oms_expect(.oms_nested(path, 3L, FALSE, 4000L, 3L, TRUE, levels = 2L), 0.05, TRUE)
})

test_that("merge moves find planted groups that single moves do not", {
  # three groups of 12 vertices, each cut in two at the start
  set.seed(1)
  z <- rep(1:3, each = 12L)
  e <- t(combn(36L, 2L))
  e <- e[runif(nrow(e)) < ifelse(z[e[, 1]] == z[e[, 2]], 0.6, 0.03), ]
  g <- graph_add_edges(graph_create(36L, directed = FALSE), e)
  ge <- graph_edges(g)
  vz <- 2L * z - (runif(36L) < 0.5)
  planted <- overlap_description_length(overlap_block_state(g, half_edges = cbind(z[ge[, 1]], z[ge[, 2]])))
  st <- overlap_block_state(g, half_edges = cbind(vz[ge[, 1]], vz[ge[, 2]]))
  set.seed(2)
  with_moves <- overlap_mcmc_sweep(st, beta = Inf, niter = 40L)
  without <- overlap_mcmc_sweep(st, beta = Inf, niter = 40L, multiflip = FALSE)
  expect_gt(with_moves$multiflip_accepted[["merge"]], 0)
  expect_equal(with_moves$entropy, planted, tolerance = 1e-8)
  expect_gt(without$entropy, planted + 10)
  expect_equal(overlap_description_length(with_moves$state), with_moves$entropy, tolerance = 1e-8)
})

test_that("overlap_mcmc_sweep checks multiflip and gibbs_sweeps", {
  g <- graph_add_edges(graph_create(3L, directed = FALSE), rbind(c(1, 2), c(2, 3)))
  st <- overlap_block_state(g)
  expect_error(overlap_mcmc_sweep(st, multiflip = NA), "multiflip must be TRUE or FALSE")
  expect_error(overlap_mcmc_sweep(st, gibbs_sweeps = 0L), "gibbs_sweeps must be a positive integer")
  r <- overlap_mcmc_sweep(st, niter = 5L, multiflip = FALSE)
  expect_named(r$multiflip_attempts, c("split", "merge", "mergesplit"))
  expect_true(all(r$multiflip_attempts == 0))
  r <- overlap_mcmc_sweep(st, niter = 5L, gibbs_sweeps = 1L)
  expect_equal(sum(r$multiflip_attempts), 15)
  # zero-temperature sweeps only go down
  r <- overlap_mcmc_sweep(st, beta = Inf, niter = 5L)
  expect_lte(r$dS, 0)
  expect_equal(overlap_description_length(r$state), r$entropy, tolerance = 1e-8)
})
