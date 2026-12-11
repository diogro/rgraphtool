# Merge-split samplers against exact enumeration of all set partitions.
# The weighted, planted-partition and layered merge-split moves used wrong
# proposal probabilities and a state-dependent number of attempts per sweep
# (TV 0.07-0.15 vs exact); with the corrected moves TV is at the sampling
# noise level of single-node moves.
.set_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.canon <- function(b) paste(match(b, unique(b)), collapse = "")
.posterior_tv <- function(mk, dl, n, nsamples, seed = 7L) {
  parts <- .set_partitions(n)
  S <- vapply(parts, function(b) dl(mk(as.integer(b))), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(parts, .canon, "")
  set.seed(seed)
  sp <- sample_posterior(mk(rep(1L, n)), nsamples = nsamples, thin = 2L, burnin = 100L,
                         multiflip = TRUE)
  lab <- vapply(sp$samples, .canon, "")
  emp <- as.numeric(table(factor(lab, levels = names(p)))) / length(lab)
  0.5 * sum(abs(emp - p))
}

test_that("weighted merge-split samples the exact posterior", {
  N <- 6L
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6), c(4, 6), c(3, 4), c(2, 2))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  set.seed(2)
  graph_set_edge_property(g, "w", rexp(graph_num_edges(g)))
  mk <- function(b) weighted_block_state(g, "w", "real-exponential", blocks = b,
                                         degree_corrected = FALSE)
  expect_lt(.posterior_tv(mk, weighted_description_length, N, 15000L), 0.03)
})

test_that("planted-partition and layered merge-split sample the exact posterior", {
  N <- 5L
  ed <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5))
  g <- graph_add_edges(graph_create(N, directed = FALSE), ed,
                       properties = list(layer = c(1L, 1L, 2L, 2L, 1L, 2L)))
  dl <- function(st) rgraphtool:::state_description_length(st)
  expect_lt(.posterior_tv(function(b) pp_block_state(g, b), dl, N, 15000L), 0.03)
  expect_lt(.posterior_tv(function(b) layered_block_state(g, "layer", independent = FALSE, blocks = b),
                          dl, N, 15000L), 0.03)
  expect_lt(.posterior_tv(function(b) layered_block_state(g, "layer", independent = TRUE, blocks = b),
                          dl, N, 15000L), 0.03)
})

test_that("nested weighted MCMC changes B and samples the exact hierarchy posterior", {
  # Regression: level moves never created or removed groups, so B was fixed
  # at every level and samples were conditional on the starting hierarchy.
  N <- 5L
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  set.seed(3)
  w <- rexp(nrow(e))
  mk <- function(b0, b1) nested_weighted_block_state(
    g, weights = w, types = "real-exponential",
    levels = list(b0, b1, rep(1L, max(b1))), degree_corrected = FALSE
  )
  key <- function(b0, b1) {
    u <- unique(b0)
    b1r <- b1[u]
    paste(.canon(b0), .canon(b1r), sep = "|")
  }
  H <- list()
  for (b0 in .set_partitions(N)) for (b1 in .set_partitions(max(b0))) H[[length(H) + 1L]] <- list(b0, b1)
  S <- vapply(H, function(h) nested_weighted_description_length(mk(h[[1]], h[[2]])), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, function(h) key(h[[1]], h[[2]]), "")
  set.seed(11)
  sp <- sample_posterior(mk(rep(1L, N), 1L), nsamples = 12000L, thin = 1L, burnin = 200L,
                         mcmc_args = list(d = 0.3))
  ks <- vapply(sp$samples, function(s) key(s[[1]], s[[2]]), "")
  expect_true(all(ks %in% names(p)))
  expect_gt(length(unique(vapply(sp$samples, function(s) max(s[[1]]), 1L))), 1L)
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
  expect_lt(0.5 * sum(abs(emp - p)), 0.03)
})

test_that("nested weighted MCMC changes the top level and minimizers pad the hierarchy", {
  N <- 5L
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  set.seed(3)
  w <- rexp(nrow(e))
  mk <- function(b0, b1) nested_weighted_block_state(
    g, weights = w, types = "real-exponential", levels = list(b0, b1), degree_corrected = FALSE
  )
  key <- function(b0, b1) paste(.canon(b0), .canon(b1[unique(b0)]), sep = "|")
  H <- list()
  for (b0 in .set_partitions(N)) for (b1 in .set_partitions(max(b0))) H[[length(H) + 1L]] <- list(b0, b1)
  S <- vapply(H, function(h) nested_weighted_description_length(mk(h[[1]], h[[2]])), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, function(h) key(h[[1]], h[[2]]), "")
  set.seed(11)
  sp <- sample_posterior(mk(rep(1L, N), 1L), nsamples = 12000L, thin = 1L, burnin = 200L,
                         mcmc_args = list(d = 0.3))
  ks <- vapply(sp$samples, function(s) key(s[[1]], s[[2]]), "")
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
  expect_lt(0.5 * sum(abs(emp - p)), 0.03)
  expect_gt(max(vapply(sp$samples, function(s) max(s[[2]]), 1L)), 1L)  # top level split

  # minimizers keep graph-tool's depth ceil(log2 N) + 1 (padding has zero DL)
  m <- minimize_nested_weighted_blockmodel_dl(g, weights = w, types = "real-exponential")
  expect_length(m$levels, ceiling(log2(N)) + 1L)
  lv <- m$levels
  expect_equal(nested_weighted_description_length(m),
               nested_weighted_description_length(nested_weighted_block_state(
                 g, weights = w, types = "real-exponential", levels = lv[seq_len(2L)])),
               tolerance = 1e-9)
})

test_that("weighted planted-partition merge-split samples the exact posterior", {
  N <- 5L
  ed <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(N, FALSE), ed)
  set.seed(3)
  graph_set_edge_property(g, "w", rnorm(graph_num_edges(g)))
  for (uniform in c(FALSE, TRUE)) {
    mk <- function(b) pp_block_state(g, b, uniform = uniform, weights = "w", types = "real-normal")
    expect_lt(.posterior_tv(mk, pp_description_length, N, 15000L), 0.03)
  }
})

test_that("bipartite merge-split samples the exact posterior", {
  # Regression: the merge and split moves left the probability of choosing a
  # merge or a split out of the acceptance ratio, and took the reverse of a
  # merge to choose among all blocks where the split chooses among blocks of
  # two or more vertices. TV against enumeration was 0.28 (bipartite edge
  # prior) and 0.08 (unipartite); single-vertex moves alone gave 0.02.
  A <- rbind(c(3, 0, 2, 0), c(0, 2, 3, 2), c(0, 0, 3, 2))
  g <- bipartite_graph(A, weight_mode = "multigraph")
  rows <- .set_partitions(nrow(A))
  cols <- .set_partitions(ncol(A))
  states <- list()
  for (a in rows) for (b in cols) states[[length(states) + 1L]] <- c(a, max(a) + b)
  for (ep in c("bipartite", "unipartite")) {
    S <- vapply(states, function(b) bipartite_description_length(
      bipartite_block_state(g, blocks = b, edge_prior = ep)), numeric(1))
    p <- exp(-(S - min(S)))
    p <- p / sum(p)
    names(p) <- vapply(states, .canon, "")
    set.seed(5)
    sp <- sample_posterior(bipartite_block_state(g, blocks = states[[1L]], edge_prior = ep),
                           nsamples = 20000L, thin = 2L, burnin = 200L, multiflip = TRUE)
    lab <- vapply(sp$samples, .canon, "")
    expect_true(all(lab %in% names(p)))
    emp <- as.numeric(table(factor(lab, levels = names(p)))) / length(lab)
    expect_lt(0.5 * sum(abs(emp - p)), 0.04)
  }
})

test_that("bipartite sweeps at beta = Inf never lengthen the description", {
  # Regression: a rejected move was coded as log probability -1, so 37% of
  # the moves that lengthened the description were made. From one block per
  # side, 50 greedy sweeps of a 40 x 40 count matrix went from 1633 to 1800.
  set.seed(1)
  n <- 40L
  z <- rep(1:4, each = n / 4L)
  rate <- matrix(0.15, 4, 4)
  diag(rate) <- 1.5
  A <- matrix(rpois(n * n, rate[cbind(rep(z, n), rep(z, each = n))]), n, n)
  g <- bipartite_graph(A, weight_mode = "count")
  for (start in list(c(rep(1L, n), rep(2L, n)), c(seq_len(n) %% 6L + 1L, 6L + z))) {
    st <- bipartite_block_state(g, blocks = start, eweight = "count")
    for (mf in c(FALSE, TRUE)) {
      set.seed(2)
      r <- mcmc_sweep(st, niter = 30L, multiflip = mf, beta = Inf)
      expect_lte(bipartite_description_length(r$state),
                 bipartite_description_length(st) + 1e-8)
    }
  }
})

test_that("nested layered MCMC samples the exact hierarchy posterior", {
  # Regression: a vertex alone in its block could move to a block under
  # another parent, with the reverse taken to be the creation of a block, and
  # the levels above level 0 never changed their number of groups. TV against
  # enumeration was 0.095; the nested weighted moves give 0.017.
  N <- 4L
  e <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(1, 4), c(2, 4), c(4, 1), c(1, 2))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  lay <- c(1L, 1L, 2L, 1L, 2L, 2L, 1L, 2L)
  key <- function(b0, b1, b2) {
    x1 <- b1[unique(b0)]
    paste(.canon(b0), .canon(x1), .canon(b2[unique(x1)]), sep = "|")
  }
  H <- list()
  for (b0 in .set_partitions(N)) for (b1 in .set_partitions(max(b0))) {
    for (b2 in .set_partitions(max(b1))) H[[length(H) + 1L]] <- list(b0, b1, b2)
  }
  S <- vapply(H, function(h) nested_layered_description_length(
    nested_layered_block_state(g, layers = lay, levels = h)), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, function(h) key(h[[1]], h[[2]], h[[3]]), "")
  set.seed(3)
  st <- nested_layered_block_state(g, layers = lay, levels = list(c(1L, 1L, 2L, 2L), c(1L, 1L), 1L))
  sp <- sample_posterior(st, nsamples = 20000L, thin = 2L, burnin = 200L,
                         mcmc_args = list(d = 0.3))
  ks <- vapply(sp$samples, function(s) key(s[[1]], s[[2]], s[[3]]), "")
  expect_true(all(ks %in% names(p)))
  expect_gt(max(vapply(sp$samples, function(s) max(s[[2]]), 1L)), 1L)  # level 1 splits
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
  expect_lt(0.5 * sum(abs(emp - p)), 0.05)
})

test_that("nested ranked MCMC changes B and samples the exact posterior", {
  # Regression: the sweep never created or removed a group at any level, and
  # accepted every move that did not lengthen the description whatever its
  # proposal probabilities. Samples kept the starting number of groups (TV
  # against enumeration 0.87 to 0.94).
  N <- 4L
  e <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(1, 4), c(2, 4), c(4, 1), c(1, 2))
  g <- graph_add_edges(graph_create(N, directed = TRUE), e)
  perms <- function(n) {
    if (n == 1L) return(list(1L))
    do.call(c, lapply(seq_len(n), function(i) {
      lapply(perms(n - 1L), function(q) append(q + (q >= i), i, 0L))
    }))
  }
  M <- 2L
  for (uniq in c(FALSE, TRUE)) {
    mk <- function(b0, b1, u) nested_ranked_block_state(
      g, levels = list(b0, b1), u = u, M = if (uniq) NULL else M, unique = uniq,
      degree_corrected = FALSE
    )
    # the state is the partition, the rank of every group (their order, if
    # ranks are unique) and the partition of the groups
    key <- function(b0, b1, u) {
      f <- unique(b0)
      paste(.canon(b0), paste(if (uniq) rank(u[f]) - 1 else u[f], collapse = ""),
            .canon(b1[f]), sep = "|")
    }
    H <- list()
    for (b0 in .set_partitions(N)) {
      B <- max(b0)
      us <- if (uniq) {
        lapply(perms(B), function(q) q - 1)
      } else {
        x <- as.matrix(expand.grid(rep(list(0:(M - 1L)), B)))
        lapply(seq_len(nrow(x)), function(i) as.numeric(x[i, ]))
      }
      for (u in us) for (b1 in .set_partitions(B)) H[[length(H) + 1L]] <- list(b0, b1, u)
    }
    S <- vapply(H, function(h) nested_ranked_description_length(mk(h[[1]], h[[2]], h[[3]])),
                numeric(1))
    p <- exp(-(S - min(S)))
    p <- p / sum(p)
    names(p) <- vapply(H, function(h) key(h[[1]], h[[2]], h[[3]]), "")
    set.seed(4)
    st <- mk(c(1L, 1L, 2L, 2L), c(1L, 1L), c(0, 1))
    nsamp <- 10000L
    ks <- character(nsamp)
    nb <- integer(nsamp)
    for (i in seq_len(nsamp)) {
      st <- mcmc_sweep(st, niter = 2L, d = 0.3)$state
      ks[i] <- key(st$levels[[1]], st$levels[[2]], st$u)
      nb[i] <- max(st$levels[[1]])
    }
    expect_true(all(ks %in% names(p)))
    expect_setequal(unique(nb), 1:4)
    expect_equal(nested_ranked_description_length(st), S[[match(ks[nsamp], names(p))]],
                 tolerance = 1e-8)
    emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
    expect_lt(0.5 * sum(abs(emp - p)), 0.06)
  }
})

test_that("flat ranked MCMC samples the exact posterior over partitions and ranks", {
  # Regression: a new group took whatever rank its slot last had instead of a
  # proposed one (with unique ranks, sometimes a rank already in use), and a
  # merge took the reverse split to be uniform. TV against enumeration was
  # 0.05 to 0.24 in every mode, with single-vertex moves alone too.
  N <- 4L
  e <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(1, 4), c(2, 4), c(4, 1), c(1, 2))
  g <- graph_add_edges(graph_create(N, directed = TRUE), e)
  perms <- function(n) {
    if (n == 1L) return(list(1L))
    do.call(c, lapply(seq_len(n), function(i) {
      lapply(perms(n - 1L), function(q) append(q + (q >= i), i, 0L))
    }))
  }
  M <- 2L
  for (uniq in c(FALSE, TRUE)) {
    mk <- function(b, u) ranked_block_state(g, blocks = b, u = u, M = if (uniq) NULL else M,
                                            unique = uniq, degree_corrected = FALSE)
    key <- function(b, u) {
      paste(.canon(b), paste(if (uniq) rank(u[unique(b)]) - 1 else u[unique(b)], collapse = ""),
            sep = "|")
    }
    H <- list()
    for (b in .set_partitions(N)) {
      B <- max(b)
      us <- if (uniq) {
        lapply(perms(B), function(q) q - 1)
      } else {
        x <- as.matrix(expand.grid(rep(list(0:(M - 1L)), B)))
        lapply(seq_len(nrow(x)), function(i) as.numeric(x[i, ]))
      }
      for (u in us) H[[length(H) + 1L]] <- list(b, u)
    }
    S <- vapply(H, function(h) ranked_description_length(mk(h[[1]], h[[2]])), numeric(1))
    p <- exp(-(S - min(S)))
    p <- p / sum(p)
    names(p) <- vapply(H, function(h) key(h[[1]], h[[2]]), "")
    set.seed(4)
    st <- mk(c(1L, 1L, 2L, 2L), c(0, 1))
    nsamp <- 15000L
    ks <- character(nsamp)
    for (i in seq_len(nsamp)) {
      st <- mcmc_sweep(st, niter = 2L, d = 0.3, multiflip = uniq)$state
      ks[i] <- key(st$blocks, st$u)
    }
    expect_true(all(ks %in% names(p)))
    emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
    expect_lt(0.5 * sum(abs(emp - p)), 0.04)
  }
})

test_that("nested overlap MCMC samples the exact posterior and keeps the hierarchy", {
  # Regression: a new group took the parent its slot last had, while the
  # reverse of emptying a group was taken to be a creation whatever its
  # parent (TV 0.036 against enumeration). And the upper levels were handed
  # back in another group order than the half-edge labels, so every group
  # got the parent of another.
  mk <- function(g, E, h, b1) nested_overlap_block_state(
    g, half_edges = matrix(as.integer(h), E, 2L), upper_levels = list(b1),
    degree_corrected = FALSE
  )
  key <- function(h, b1) {
    h <- as.integer(h)
    paste(.canon(h), .canon(b1[unique(h)]), sep = "|")
  }
  e <- rbind(c(1, 2), c(2, 3))
  g <- graph_add_edges(graph_create(3L, directed = FALSE), e)
  H <- list()
  for (h in .set_partitions(4L)) for (b1 in .set_partitions(max(h))) H[[length(H) + 1L]] <- list(h, b1)
  S <- vapply(H, function(x) nested_overlap_description_length(mk(g, 2L, x[[1]], x[[2]])),
              numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, function(x) {
    st <- mk(g, 2L, x[[1]], x[[2]])
    key(st$half_edges, st$upper_levels[[1]])
  }, "")
  set.seed(5)
  st <- mk(g, 2L, rep(1L, 4L), 1L)
  nsamp <- 15000L
  ks <- character(nsamp)
  for (i in seq_len(nsamp)) {
    st <- overlap_mcmc_sweep(st, niter = 2L, d = 0.3)$state
    ks[i] <- key(st$half_edges, st$upper_levels[[1]])
  }
  expect_true(all(ks %in% names(p)))
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
  expect_lt(0.5 * sum(abs(emp - p)), 0.02)

  # the state handed back has the description length the sampler reports
  e3 <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 1))
  g3 <- graph_add_edges(graph_create(4L, directed = FALSE), e3)
  st <- mk(g3, 5L, c(1L, 2L, 3L, 1L, 2L, 3L, 1L, 2L, 3L, 1L), c(1L, 2L, 1L))
  set.seed(6)
  for (i in seq_len(300L)) {
    r <- overlap_mcmc_sweep(st, niter = 1L, d = 0.3)
    st <- r$state
    expect_equal(nested_overlap_description_length(st), r$entropy, tolerance = 1e-8)
  }
})

test_that("nested weighted MCMC respects B_max, and ignored settings are reported", {
  N <- 5L
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  set.seed(3)
  w <- rexp(nrow(e))
  st <- nested_weighted_block_state(g, weights = w, types = "real-exponential",
                                    levels = list(rep(1L, N), 1L), degree_corrected = FALSE)
  set.seed(11)
  sp <- sample_posterior(st, nsamples = 3000L, thin = 1L, burnin = 100L,
                         mcmc_args = list(d = 0.3, B_max = 2L))
  nb <- vapply(sp$samples, function(s) max(s[[1]]), 1L)
  expect_setequal(unique(nb), 1:2)
  expect_warning(mcmc_sweep(st, niter = 1L, psplit = 3), "psplit is ignored")
  expect_warning(mcmc_sweep(st, niter = 1L, pmerge = 0, gibbs_sweeps = 5L),
                 "pmerge, gibbs_sweeps are ignored")
})

test_that("a directed overlap state has one description length, however it was reached", {
  # Regression: a freshly built state stored vertices of degree 0 in a group's
  # degree histogram (a vertex in the group only through its in-edges), and
  # the moves never did, so the same partition had two description lengths
  # and the sampler was biased (TV 0.16 against enumeration).
  g <- graph_add_edges(graph_create(3L, directed = TRUE), rbind(c(1, 2), c(2, 3), c(3, 2)))
  st <- overlap_block_state(g, half_edges = matrix(1L, 3L, 2L), degree_corrected = TRUE,
                            degree_prior = "distributed", gen_overlap = FALSE)
  set.seed(5)
  gap <- 0
  for (i in 1:300) {
    r <- overlap_mcmc_sweep(st, beta = 1, niter = 1L, c = 0.5, d = 0.3)
    st <- r$state
    fresh <- overlap_block_state(g, half_edges = st$half_edges, degree_corrected = TRUE,
                                 degree_prior = "distributed", gen_overlap = FALSE)
    gap <- max(gap, abs(overlap_description_length(fresh) - r$entropy))
  }
  expect_lt(gap, 1e-8)
})
