# Merge, split and merge-split moves of the nested ranked, layered and
# weighted samplers (src/nested_moves.h), against exact enumeration of every
# hierarchy: the target is p proportional to exp(-DL). Each test also checks
# that the moves were accepted, so that the comparison exercises them.
skip_on_cran()

.ms_set_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.ms_canon <- function(b) paste(match(b, unique(b)), collapse = "")
# a hierarchy up to the labels of its groups
.ms_key <- function(lv) {
  out <- .ms_canon(lv[[1]])
  f <- unique(lv[[1]])
  for (l in seq_along(lv)[-1L]) {
    x <- lv[[l]][f]
    out <- paste(out, .ms_canon(x), sep = "|")
    f <- unique(x)
  }
  out
}
.ms_hierarchies <- function(N, L) {
  H <- lapply(.ms_set_partitions(N), list)
  for (l in seq_len(L - 1L)) {
    H <- do.call(c, lapply(H, function(h) {
      lapply(.ms_set_partitions(max(h[[l]])), function(b) c(h, list(b)))
    }))
  }
  H
}
.ms_perms <- function(n) {
  if (n == 1L) return(list(1L))
  do.call(c, lapply(seq_len(n), function(i) {
    lapply(.ms_perms(n - 1L), function(q) append(q + (q >= i), i, 0L))
  }))
}
# total variation between the samples and p, and the accepted moves
.ms_compare <- function(st, p, nsamples, seed) {
  set.seed(seed)
  sp <- sample_posterior(st, nsamples = nsamples, thin = 2L, burnin = 200L,
                         multiflip = TRUE, mcmc_args = list(d = 0.3))
  ks <- vapply(sp$samples, .ms_key, "")
  emp <- as.numeric(table(factor(ks, levels = names(p)))) / length(ks)
  list(tv = 0.5 * sum(abs(emp - p)), inside = all(ks %in% names(p)),
       accepted = sp$sampling$multiflip_accepted, state = sp$state,
       entropy = sp$sampling$entropy)
}

test_that("nested layered merges and splits sample the exact hierarchy posterior", {
  N <- 4L
  e <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(1, 4), c(2, 4), c(4, 1), c(1, 2))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  lay <- c(1L, 1L, 2L, 1L, 2L, 2L, 1L, 2L)
  mk <- function(h) nested_layered_block_state(g, layers = lay, independent = TRUE,
                                               levels = h, degree_corrected = TRUE)
  H <- .ms_hierarchies(N, 3L)
  S <- vapply(H, function(h) nested_layered_description_length(mk(h)), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, .ms_key, "")
  r <- .ms_compare(mk(list(c(1L, 1L, 2L, 2L), c(1L, 1L), 1L)), p, 25000L, 5L)
  expect_true(r$inside)
  expect_true(all(r$accepted[c("split", "merge", "mergesplit")] > 1000))
  expect_lt(r$tv, 0.03)
  expect_equal(nested_layered_description_length(r$state), r$entropy, tolerance = 1e-8)
})

test_that("nested weighted merges and splits sample the exact hierarchy posterior", {
  N <- 5L
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(N, directed = FALSE), e)
  set.seed(3)
  w <- rnorm(nrow(e))
  mk <- function(h) nested_weighted_block_state(g, weights = w, types = "real-normal",
                                                levels = h, degree_corrected = TRUE)
  H <- .ms_hierarchies(N, 2L)
  S <- vapply(H, function(h) nested_weighted_description_length(mk(h)), numeric(1))
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- vapply(H, .ms_key, "")
  r <- .ms_compare(mk(list(rep(1L, N), 1L)), p, 25000L, 6L)
  expect_true(r$inside)
  expect_true(all(r$accepted[c("split", "merge", "mergesplit")] > 1000))
  expect_lt(r$tv, 0.03)
  expect_equal(nested_weighted_description_length(r$state), r$entropy, tolerance = 1e-8)
})

test_that("nested ranked merges and splits sample the exact posterior", {
  # The samples hold the hierarchy and not the ranks, so the target is summed
  # over the ranks of the level-0 groups (their orders, if ranks are unique).
  N <- 4L
  e <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(1, 4), c(2, 4), c(4, 1), c(1, 2))
  g <- graph_add_edges(graph_create(N, directed = TRUE), e)
  M <- 2L
  cases <- list(list(uniq = FALSE, distance = TRUE, L = 2L),
                list(uniq = TRUE, distance = FALSE, L = 3L))
  for (cs in cases) {
    mk <- function(h, u) nested_ranked_block_state(
      g, levels = h, u = u, M = if (cs$uniq) NULL else M, unique = cs$uniq,
      distance = cs$distance, degree_corrected = TRUE
    )
    H <- .ms_hierarchies(N, cs$L)
    w <- vapply(H, function(h) {
      B <- max(h[[1]])
      us <- if (cs$uniq) {
        lapply(.ms_perms(B), function(q) q - 1)
      } else {
        x <- as.matrix(expand.grid(rep(list(0:(M - 1L)), B)))
        lapply(seq_len(nrow(x)), function(i) as.numeric(x[i, ]))
      }
      sum(vapply(us, function(u) exp(-nested_ranked_description_length(mk(h, u))),
                 numeric(1)))
    }, numeric(1))
    p <- w / sum(w)
    names(p) <- vapply(H, .ms_key, "")
    h0 <- if (cs$L == 2L) list(c(1L, 1L, 2L, 2L), c(1L, 1L)) else list(c(1L, 1L, 2L, 2L), c(1L, 1L), 1L)
    r <- .ms_compare(mk(h0, c(0, 1)), p, 25000L, 7L)
    expect_true(r$inside)
    expect_true(all(r$accepted[c("split", "merge", "mergesplit")] > 1000))
    expect_lt(r$tv, 0.03)
    expect_equal(nested_ranked_description_length(r$state), r$entropy, tolerance = 1e-8)
  }
})

test_that("nested sweeps report the description length change they made", {
  set.seed(21)
  N <- 60L
  b <- rep(1:3, length.out = N)
  src <- sample.int(N, 240L, replace = TRUE)
  dst <- vapply(src, function(s) {
    cand <- setdiff(if (runif(1) < 0.8) which(b == b[s]) else seq_len(N), s)
    cand[sample.int(length(cand), 1L)]
  }, 1L)
  e <- cbind(src, dst)
  gu <- graph_add_edges(graph_create(N, directed = FALSE), e)
  gd <- graph_add_edges(graph_create(N, directed = TRUE), e)
  lev <- list(rep(1L, N), 1L, 1L)
  states <- list(
    list(nested_layered_block_state(gu, layers = sample(1:2, nrow(e), replace = TRUE), levels = lev),
         nested_layered_description_length),
    list(nested_weighted_block_state(gu, weights = rexp(nrow(e)), types = "real-exponential",
                                     levels = lev),
         nested_weighted_description_length),
    list(nested_ranked_block_state(gd, levels = lev, unique = TRUE),
         nested_ranked_description_length),
    list(nested_ranked_block_state(gd, levels = lev, unique = FALSE, M = 3L, distance = TRUE),
         nested_ranked_description_length)
  )
  for (x in states) {
    st <- x[[1]]
    dl <- x[[2]]
    for (mf in c(TRUE, FALSE)) {
      r <- mcmc_sweep(st, niter = 30L, d = 0.05, multiflip = mf)
      expect_equal(dl(r$state), r$entropy, tolerance = 1e-8)
      expect_equal(r$dS, r$entropy - dl(st), tolerance = 1e-7)
      if (mf) {
        expect_gt(sum(r$multiflip_accepted), 0)
      } else {
        expect_equal(sum(r$multiflip_accepted), 0)
      }
    }
  }
})

test_that("merges and splits find planted groups from one group", {
  # With single-node moves the number of groups grows one node at a time;
  # a split divides a group at once.
  set.seed(42)
  N <- 200L
  b <- rep(1:4, length.out = N)
  src <- sample.int(N, 1000L, replace = TRUE)
  dst <- vapply(src, function(s) {
    cand <- setdiff(if (runif(1) < 0.85) which(b == b[s]) else seq_len(N), s)
    cand[sample.int(length(cand), 1L)]
  }, 1L)
  g <- graph_add_edges(graph_create(N, directed = FALSE), cbind(src, dst))
  lay <- sample(1:2, 1000L, replace = TRUE)
  st <- nested_layered_block_state(g, layers = lay, levels = list(rep(1L, N), 1L))
  set.seed(1)
  r <- mcmc_sweep(st, niter = 100L, multiflip = TRUE)
  tab <- table(r$state$levels[[1]], b)
  expect_gte(nrow(tab), 4L)
  # nearly every node is in the group that holds most of its planted group
  expect_gt(sum(apply(tab, 2L, max)) / N, 0.9)
  expect_lt(r$entropy, nested_layered_description_length(st))
})

test_that("a nested layered hierarchy keeps its parents whatever the label order", {
  # Regression: the levels were renumbered by first appearance, so a
  # hierarchy whose level-0 labels were not in that order had its level-1
  # partition handed to the wrong groups (every mcmc_sweep() from R could
  # scramble the hierarchy it had just returned).
  e <- rbind(c(1, 2), c(1, 2), c(1, 2), c(3, 4), c(1, 3), c(2, 5), c(4, 5), c(4, 5))
  g <- graph_add_edges(graph_create(5L, directed = FALSE), e)
  lay <- c(1L, 1L, 2L, 1L, 2L, 2L, 1L, 2L)
  dl <- function(h) nested_layered_description_length(
    nested_layered_block_state(g, layers = lay, levels = h))
  # groups {1,2}, {3,4}, {5}; the first two share a parent
  a <- dl(list(c(1L, 1L, 2L, 2L, 3L), c(1L, 1L, 2L)))
  b <- dl(list(c(3L, 3L, 1L, 1L, 2L), c(1L, 2L, 1L)))
  # the same groups with {5} sharing the parent of {1,2}
  d <- dl(list(c(1L, 1L, 2L, 2L, 3L), c(1L, 2L, 1L)))
  expect_equal(a, b, tolerance = 1e-10)
  expect_gt(abs(a - d), 1e-6)
})

test_that("nested samplers read multiflip and the per-level c, and report ls_shuffle", {
  e <- rbind(c(1, 2), c(2, 3), c(1, 3), c(3, 4), c(4, 5), c(2, 5), c(1, 4))
  g <- graph_add_edges(graph_create(5L, directed = FALSE), e)
  set.seed(3)
  st <- nested_weighted_block_state(g, weights = rexp(nrow(e)), types = "real-exponential",
                                    levels = list(rep(1L, 5L), 1L), degree_corrected = FALSE)
  set.seed(1)
  r <- mcmc_sweep(st, niter = 200L, d = 0.3, c = c(0.5, Inf))
  expect_named(r$multiflip_accepted, c("split", "merge", "mergesplit"))
  expect_equal(nested_weighted_description_length(r$state), r$entropy, tolerance = 1e-8)
  expect_warning(mcmc_sweep(st, niter = 1L, ls_shuffle = FALSE), "ls_shuffle is ignored")
})
