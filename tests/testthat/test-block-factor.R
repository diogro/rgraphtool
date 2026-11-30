# Nested block-factor sampler: exactness against full enumeration, false
# structure on noise, recovery of planted blocks and programs.

bf_tpart <- function(n, B, slg) if (n <= 0) 0 else lchoose(n - 1, B - 1) + lgamma(n + 1) - slg - lgamma(B + 1) + log(n)
bf_troot <- function(B, R) if (B <= 0) 0 else log(B + 1) + lchoose(B, R)
bf_lse <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
bf_rgs <- function(n) {
  out <- list(1L)
  for (k in 2:n) out <- unlist(lapply(out, function(p) lapply(1:(max(p) + 1L), function(v) c(p, v))), recursive = FALSE)
  out
}
bf_key <- function(b) paste(match(b, unique(b)), collapse = "")
bf_grid <- function(G) -1 + (2 * seq_len(G) - 1) / G
# exact log posterior of a structure: multivariate normal over d i.i.d. columns
bf_ldens <- function(Z, C) {
  R <- chol(C)
  -ncol(Z) * sum(log(diag(R))) - 0.5 * sum(backsolve(R, Z, transpose = TRUE)^2)
}

test_that("one- and two-level samplers match the enumerated posterior", {
  G <- 4L; ag <- bf_grid(G); N <- 4L
  parts <- bf_rgs(N)
  lgrid <- as.matrix(expand.grid(rep(list(ag), N)))
  set.seed(8); d <- 8L
  g <- rnorm(d); f1 <- 0.8 * g + 0.6 * rnorm(d); f2 <- -0.7 * g + 0.71 * rnorm(d)
  X <- rbind(0.8 * f1 + 0.6 * rnorm(d), 0.8 * f1 + 0.6 * rnorm(d),
             0.8 * f2 + 0.6 * rnorm(d), 0.75 * f2 + 0.66 * rnorm(d))
  Z <- X / sqrt(rowSums(X^2) / d)
  marg <- function(b, cy) {
    ll <- apply(lgrid, 1, function(l) { C <- outer(l, l) * cy[b, b]; diag(C) <- 1; bf_ldens(Z, C) })
    bf_lse(ll) - N * log(G)
  }
  # one level: every group a root, no root indicators
  lp1 <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + marg(b, diag(B))
  }, numeric(1))
  ex1 <- exp(lp1 - bf_lse(lp1)); names(ex1) <- vapply(parts, bf_key, "")
  # two levels: two free groups may share a parent
  st <- list()
  for (b in parts) {
    B <- max(b); sz <- tabulate(b, B); free <- which(sz >= 2L)
    pr <- -bf_tpart(N, B, sum(lgamma(sz + 1)))
    st[[paste0(bf_key(b), "|root")]] <- pr - bf_troot(length(free), length(free)) + marg(b, diag(B))
    if (length(free) == 2L) {
      up <- c()
      for (a1 in ag) for (a2 in ag) {
        cy <- diag(B); cy[free[1], free[2]] <- cy[free[2], free[1]] <- a1 * a2
        up <- c(up, pr - bf_troot(2, 0) - bf_tpart(2, 1, lgamma(3)) - 2 * log(G) + marg(b, cy))
      }
      st[[paste0(bf_key(b), "|up")]] <- bf_lse(up)
    }
  }
  lp2 <- unlist(st); ex2 <- exp(lp2 - bf_lse(lp2))
  for (sm in c(0L, 3L)) {
    set.seed(1)
    p1 <- sample_block_factor(Z, levels = 1L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L, merge_split = sm)
    k1 <- vapply(p1$chains[[1]]$samples, function(s) bf_key(s[, 1]), "")
    fr1 <- as.numeric(table(factor(k1, levels = names(ex1)))) / length(k1)
    expect_lt(0.5 * sum(abs(fr1 - ex1)), 0.03)
    set.seed(2)
    p2 <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L, merge_split = sm)
    k2 <- vapply(p2$chains[[1]]$samples, function(s)
      paste0(bf_key(s[, 1]), if (any(s[, 2] >= 1e6)) "|up" else "|root"), "")
    fr2 <- as.numeric(table(factor(k2, levels = names(ex2)))) / length(k2)
    expect_lt(0.5 * sum(abs(fr2 - ex2)), 0.03)
  }
})

test_that("noise stays unstructured and planted programs are recovered", {
  set.seed(3)
  noise <- matrix(rnorm(150 * 100), 150, 100)
  pn <- sample_block_factor(noise, sweeps = 30L, burnin = 30L)
  tr <- pn$chains[[1]]$trace
  # Share of genes grouped on pure noise, over 400 seeds: median 0.02, 99th
  # percentile 0.12, maximum 0.15; it also varies by platform for one seed
  # (0.04 on macOS, 0.13 on Linux at seed 3). 0.25 is about twice the tail.
  expect_lt(mean(tr[31:60, "genes_grouped"]) / 150, 0.25)
  # 3 programs x 3 blocks x 20 genes
  set.seed(4); d <- 150L
  g <- matrix(rnorm(3 * d), 3, d)
  a <- runif(9, 0.6, 0.9) * rep(c(1, -1, 1), 3)
  f <- a * g[rep(1:3, each = 3), ] + sqrt(1 - a^2) * matrix(rnorm(9 * d), 9, d)
  b <- rep(1:9, each = 20); lam <- runif(180, 0.5, 0.85)
  X <- lam * f[b, ] + sqrt(1 - lam^2) * matrix(rnorm(180 * d), 180, d)
  p <- sample_block_factor(X, sweeps = 100L, burnin = 100L, chains = 2L)
  expect_s3_class(p, "block_factor_posterior")
  l1 <- block_factor_labels(p, 1)
  l2 <- block_factor_labels(p, 2)
  expect_gt(partition_overlap(l1, b), 0.95)
  expect_gt(partition_overlap(l2, rep(1:3, each = 60)), 0.95)
  rb <- block_factor_robustness(p, level = 1)
  expect_true(all(rb$robustness >= 0.8))
  expect_true(all(block_factor_robustness(p, level = 1, sample = "last")$robustness >= 0.7))
  expect_gt(partition_overlap(block_factor_labels(p, 1, sample = "consensus"), b), 0.95)
  expect_output(print(p), "level 2")
})

test_that("positive loadings separate anti-correlated items", {
  set.seed(5); d <- 120L
  f <- rnorm(d)
  X <- rbind(t(replicate(15, 0.8 * f + 0.6 * rnorm(d))), t(replicate(15, -0.8 * f + 0.6 * rnorm(d))))
  free <- sample_block_factor(X, sweeps = 20L, burnin = 20L)
  pos <- sample_block_factor(X, positive = TRUE, sweeps = 20L, burnin = 20L)
  side <- rep(1:2, each = 15)
  expect_equal(length(unique(block_factor_labels(free, 1))), 1L)
  expect_equal(as.integer(table(block_factor_labels(pos, 1), side) > 0), c(1L, 0L, 0L, 1L))
  # the two anti-correlated blocks share a level-2 parent
  expect_equal(length(unique(block_factor_labels(pos, 2))), 1L)
})

test_that("sample_block_factor validates its input", {
  expect_error(sample_block_factor(matrix(1, 1, 3)), "at least 2")
  expect_error(sample_block_factor(matrix(c(1, NA, 3, 4), 2)), "finite")
  expect_error(sample_block_factor(rbind(c(0, 0), c(1, 2))), "all zero")
  expect_error(sample_block_factor(matrix(rnorm(20), 4), init = 1:3), "every row")
  expect_error(block_factor_robustness(sample_block_factor(matrix(rnorm(20), 4), sweeps = 2L, burnin = 1L, thin = 1L)),
               "two chains")
})

test_that("program-level merge-split leaves the posterior unchanged", {
  # Enumeration cannot reach splits above the items (they need 4 groups), so
  # compare the sampler with the move on and off: same posterior over the
  # level-2 partitions of 8 well-separated blocks.
  set.seed(11); d <- 40L; K <- 8L
  g <- matrix(rnorm(2 * d), 2, d)
  a <- c(0.45, 0.4, -0.45, 0.4, 0.45, 0.4, 0.45, -0.4)
  f <- a * g[rep(1:2, each = 4), ] + sqrt(1 - a^2) * matrix(rnorm(K * d), K, d)
  b <- rep(1:K, each = 12)
  X <- 0.9 * f[b, ] + sqrt(1 - 0.81) * matrix(rnorm(length(b) * d), length(b), d)
  first <- match(1:K, b)
  run <- function(up, seed) {
    set.seed(seed)
    p <- sample_block_factor(X, init = b, levels = 2L, grid = 8L, sweeps = 20000L, burnin = 300L,
                             thin = 2L, merge_split = c(5L, up))
    keys <- vapply(p$chains[[1]]$samples, function(m) {
      v <- m[first, 2]; paste(match(v, unique(v)), collapse = "") }, "")
    list(keys = keys, up = sum(p$chains[[1]]$trace[, c("split_upper", "merge_upper")]))
  }
  off <- run(0L, 1); off2 <- run(0L, 2); on <- run(20L, 3)
  expect_equal(off$up, 0)
  expect_gt(on$up, 1000)
  lev <- unique(c(off$keys, off2$keys, on$keys))
  fq <- function(r) as.numeric(table(factor(r$keys, lev))) / length(r$keys)
  tv <- function(x, y) 0.5 * sum(abs(fq(x) - fq(y)))
  noise <- tv(off, off2)
  expect_lt(tv(off, on), noise + 0.03)
  expect_lt(tv(off2, on), noise + 0.03)
  # the dominant state has the same mass
  top <- names(which.max(table(off$keys)))
  expect_equal(mean(on$keys == top), mean(off$keys == top), tolerance = 0.05)
})

test_that("layered samplers match the enumerated posterior", {
  # Two layers share the tree and have their own loadings: the likelihood of a
  # structure is the product over layers of the one-layer marginal.
  G <- 4L; ag <- bf_grid(G); N <- 4L
  parts <- bf_rgs(N)
  lgrid <- as.matrix(expand.grid(rep(list(ag), N)))
  set.seed(18); d1 <- 6L; d2 <- 5L
  mk <- function(d, r12, r34) {
    f1 <- rnorm(d); f2 <- rnorm(d)
    X <- rbind(r12 * f1 + sqrt(1 - r12^2) * rnorm(d), r12 * f1 + sqrt(1 - r12^2) * rnorm(d),
               r34 * f2 + sqrt(1 - r34^2) * rnorm(d), -r34 * f2 + sqrt(1 - r34^2) * rnorm(d))
    X / sqrt(rowSums(X^2) / d)
  }
  # items 1 and 2 share a factor in the first layer only
  Zs <- list(mk(d1, 0.85, 0.8), mk(d2, 0, 0.8))
  marg1 <- function(Zl, b, cy) {
    ll <- apply(lgrid, 1, function(l) { C <- outer(l, l) * cy[b, b]; diag(C) <- 1; bf_ldens(Zl, C) })
    bf_lse(ll) - N * log(G)
  }
  marg <- function(b, cy) sum(vapply(Zs, marg1, numeric(1), b = b, cy = cy))
  lp1 <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + marg(b, diag(B))
  }, numeric(1))
  ex1 <- exp(lp1 - bf_lse(lp1)); names(ex1) <- vapply(parts, bf_key, "")
  st <- list()
  for (b in parts) {
    B <- max(b); sz <- tabulate(b, B); free <- which(sz >= 2L)
    pr <- -bf_tpart(N, B, sum(lgamma(sz + 1)))
    st[[paste0(bf_key(b), "|root")]] <- pr - bf_troot(length(free), length(free)) + marg(b, diag(B))
    if (length(free) == 2L) {
      # the parent's loadings are one pair per layer
      up <- vapply(Zs, function(Zl) {
        v <- c()
        for (a1 in ag) for (a2 in ag) {
          cy <- diag(B); cy[free[1], free[2]] <- cy[free[2], free[1]] <- a1 * a2
          v <- c(v, -2 * log(G) + marg1(Zl, b, cy))
        }
        bf_lse(v)
      }, numeric(1))
      st[[paste0(bf_key(b), "|up")]] <- pr - bf_troot(2, 0) - bf_tpart(2, 1, lgamma(3)) + sum(up)
    }
  }
  lp2 <- unlist(st); ex2 <- exp(lp2 - bf_lse(lp2))
  Z <- cbind(Zs[[1]], Zs[[2]])
  lay <- rep(c("a", "b"), c(d1, d2))
  for (sm in c(0L, 3L)) {
    set.seed(1)
    p1 <- sample_block_factor(Z, levels = 1L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = 0)
    k1 <- vapply(p1$chains[[1]]$samples, function(s) bf_key(s[, 1]), "")
    fr1 <- as.numeric(table(factor(k1, levels = names(ex1)))) / length(k1)
    expect_lt(0.5 * sum(abs(fr1 - ex1)), 0.03)
    set.seed(2)
    p2 <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = 0)
    k2 <- vapply(p2$chains[[1]]$samples, function(s)
      paste0(bf_key(s[, 1]), if (any(s[, 2] >= 1e6)) "|up" else "|root"), "")
    fr2 <- as.numeric(table(factor(k2, levels = names(ex2)))) / length(k2)
    expect_lt(0.5 * sum(abs(fr2 - ex2)), 0.03)
  }
  # the layered posterior differs from the pooled one, so the test can fail
  pooled <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + marg1(Z / sqrt(rowSums(Z^2) / ncol(Z)), b, diag(B))
  }, numeric(1))
  expect_gt(0.5 * sum(abs(exp(pooled - bf_lse(pooled)) - ex1)), 0.05)
  expect_equal(colnames(p1$chains[[1]]$loadings), c("a", "b"))
  expect_error(sample_block_factor(Z, layers = lay[-1]), "one layer for every column")
  # columns need not be grouped by layer
  set.seed(5); a <- sample_block_factor(Z, levels = 1L, sweeps = 20L, burnin = 5L, layers = lay)
  perm <- sample(ncol(Z))
  set.seed(5); b2 <- sample_block_factor(Z[, perm], levels = 1L, sweeps = 20L, burnin = 5L, layers = lay[perm])
  expect_equal(a$layer_sizes, c(a = d1, b = d2))
  expect_equal(unname(b2$layer_sizes[c("a", "b")]), c(d1, d2))
})

test_that("layered samplers with a spike at zero match the enumerated posterior", {
  # An item's loading in a layer is zero with probability pi, else uniform on
  # the grid, given that it is not zero in both layers. The likelihood
  # factorizes over layers; the prior couples them through that condition.
  G <- 4L; ag <- bf_grid(G); N <- 4L; pi0 <- 0.5
  vals <- c(ag, 0)                                  # grid plus the spike
  wts <- c(rep((1 - pi0) / G, G), pi0)
  cfg <- as.matrix(expand.grid(rep(list(seq_len(G + 1L)), N)))   # 625 x 4
  parts <- bf_rgs(N)
  set.seed(28); d1 <- 6L; d2 <- 5L
  mk <- function(d, r12, r34) {
    f1 <- rnorm(d); f2 <- rnorm(d)
    X <- rbind(r12 * f1 + sqrt(1 - r12^2) * rnorm(d), r12 * f1 + sqrt(1 - r12^2) * rnorm(d),
               r34 * f2 + sqrt(1 - r34^2) * rnorm(d), -r34 * f2 + sqrt(1 - r34^2) * rnorm(d))
    X / sqrt(rowSums(X^2) / d)
  }
  Zs <- list(mk(d1, 0.85, 0.8), mk(d2, 0, 0.8))
  # log prior weight of every pair of per-layer configurations
  M <- outer(wts, wts); M[G + 1L, G + 1L] <- 0; M <- M / (1 - pi0^2)
  lW <- Reduce(`+`, lapply(seq_len(N), function(i) log(M[cfg[, i], cfg[, i]])))
  # log likelihood of a layer for every configuration of its loadings
  lik <- function(Zl, b, cy) apply(cfg, 1, function(k) {
    l <- vals[k]; C <- outer(l, l) * cy[b, b]; diag(C) <- 1; bf_ldens(Zl, C)
  })
  comb <- function(l1, l2) bf_lse(as.numeric(lW + outer(l1, l2, `+`)))
  lp1 <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + comb(lik(Zs[[1]], b, diag(B)), lik(Zs[[2]], b, diag(B)))
  }, numeric(1))
  ex1 <- exp(lp1 - bf_lse(lp1)); names(ex1) <- vapply(parts, bf_key, "")
  st <- list()
  for (b in parts) {
    B <- max(b); sz <- tabulate(b, B); free <- which(sz >= 2L)
    pr <- -bf_tpart(N, B, sum(lgamma(sz + 1)))
    st[[paste0(bf_key(b), "|root")]] <- pr - bf_troot(length(free), length(free)) +
      comb(lik(Zs[[1]], b, diag(B)), lik(Zs[[2]], b, diag(B)))
    if (length(free) == 2L) {
      # the parent's loadings stay uniform, one pair per layer
      up <- lapply(Zs, function(Zl) {
        acc <- NULL
        for (a1 in ag) for (a2 in ag) {
          cy <- diag(B); cy[free[1], free[2]] <- cy[free[2], free[1]] <- a1 * a2
          acc <- cbind(acc, lik(Zl, b, cy))
        }
        apply(acc, 1, bf_lse) - 2 * log(G)
      })
      st[[paste0(bf_key(b), "|up")]] <- pr - bf_troot(2, 0) - bf_tpart(2, 1, lgamma(3)) +
        comb(up[[1]], up[[2]])
    }
  }
  lp2 <- unlist(st); ex2 <- exp(lp2 - bf_lse(lp2))
  Z <- cbind(Zs[[1]], Zs[[2]])
  lay <- rep(c("a", "b"), c(d1, d2))
  for (sm in c(0L, 3L)) {
    set.seed(1)
    p1 <- sample_block_factor(Z, levels = 1L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = pi0)
    k1 <- vapply(p1$chains[[1]]$samples, function(s) bf_key(s[, 1]), "")
    fr1 <- as.numeric(table(factor(k1, levels = names(ex1)))) / length(k1)
    expect_lt(0.5 * sum(abs(fr1 - ex1)), 0.03)
    set.seed(2)
    p2 <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = pi0)
    k2 <- vapply(p2$chains[[1]]$samples, function(s)
      paste0(bf_key(s[, 1]), if (any(s[, 2] >= 1e6)) "|up" else "|root"), "")
    fr2 <- as.numeric(table(factor(k2, levels = names(ex2)))) / length(k2)
    expect_lt(0.5 * sum(abs(fr2 - ex2)), 0.03)
  }
  # no item is ever zero in every layer, and zeros do occur
  ld <- p1$chains[[1]]$sample_loadings
  expect_false(any(vapply(ld, function(m) any(rowSums(m != 0) == 0), logical(1))))
  expect_gt(mean(vapply(ld, function(m) mean(m == 0), numeric(1))), 0.05)
  # the spike posterior differs from the uniform-loadings one, so the test can fail
  unif <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    k4 <- cfg[apply(cfg, 1, function(k) all(k <= G)), , drop = FALSE]
    l1 <- lik(Zs[[1]], b, diag(B))[apply(cfg, 1, function(k) all(k <= G))]
    l2 <- lik(Zs[[2]], b, diag(B))[apply(cfg, 1, function(k) all(k <= G))]
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + bf_lse(l1) + bf_lse(l2) - 2 * N * log(G)
  }, numeric(1))
  expect_gt(0.5 * sum(abs(exp(unif - bf_lse(unif)) - ex1)), 0.03)
  expect_error(sample_block_factor(Z, layers = lay, grid = 5L, spike = 0.5), "even")
  expect_error(sample_block_factor(Z, layers = lay, spike = 1), "spike")
})

test_that("layered samplers with the count prior match the enumerated posterior", {
  # For a block of n items and a layer, the number k of non-zero loadings is
  # uniform on 0..n and the set uniform given k; non-zero loadings are uniform
  # on the grid. The prior factorizes over layers and blocks.
  G <- 4L; ag <- bf_grid(G); N <- 4L
  vals <- c(ag, 0)
  cfg <- as.matrix(expand.grid(rep(list(seq_len(G + 1L)), N)))
  on <- cfg <= G
  parts <- bf_rgs(N)
  set.seed(38); d1 <- 6L; d2 <- 5L
  mk <- function(d, r12, r34) {
    f1 <- rnorm(d); f2 <- rnorm(d)
    X <- rbind(r12 * f1 + sqrt(1 - r12^2) * rnorm(d), r12 * f1 + sqrt(1 - r12^2) * rnorm(d),
               r34 * f2 + sqrt(1 - r34^2) * rnorm(d), -r34 * f2 + sqrt(1 - r34^2) * rnorm(d))
    X / sqrt(rowSums(X^2) / d)
  }
  Zs <- list(mk(d1, 0.85, 0.8), mk(d2, 0, 0.8))
  lprior <- function(b) {
    out <- numeric(nrow(cfg))
    for (g in unique(b)) {
      idx <- which(b == g); n <- length(idx)
      k <- rowSums(on[, idx, drop = FALSE])
      out <- out - log(n + 1) - lchoose(n, k) - k * log(G)
    }
    out
  }
  lik <- function(Zl, b, cy) apply(cfg, 1, function(k) {
    l <- vals[k]; C <- outer(l, l) * cy[b, b]; diag(C) <- 1; bf_ldens(Zl, C)
  })
  marg <- function(b, per_layer) sum(vapply(per_layer, function(l) bf_lse(lprior(b) + l), numeric(1)))
  lp1 <- vapply(parts, function(b) {
    B <- max(b); sz <- tabulate(b, B)
    -bf_tpart(N, B, sum(lgamma(sz + 1))) + marg(b, lapply(Zs, lik, b = b, cy = diag(B)))
  }, numeric(1))
  ex1 <- exp(lp1 - bf_lse(lp1)); names(ex1) <- vapply(parts, bf_key, "")
  st <- list()
  for (b in parts) {
    B <- max(b); sz <- tabulate(b, B); free <- which(sz >= 2L)
    pr <- -bf_tpart(N, B, sum(lgamma(sz + 1)))
    st[[paste0(bf_key(b), "|root")]] <- pr - bf_troot(length(free), length(free)) +
      marg(b, lapply(Zs, lik, b = b, cy = diag(B)))
    if (length(free) == 2L) {
      up <- lapply(Zs, function(Zl) {
        acc <- NULL
        for (a1 in ag) for (a2 in ag) {
          cy <- diag(B); cy[free[1], free[2]] <- cy[free[2], free[1]] <- a1 * a2
          acc <- cbind(acc, lik(Zl, b, cy))
        }
        apply(acc, 1, bf_lse) - 2 * log(G)
      })
      st[[paste0(bf_key(b), "|up")]] <- pr - bf_troot(2, 0) - bf_tpart(2, 1, lgamma(3)) + marg(b, up)
    }
  }
  lp2 <- unlist(st); ex2 <- exp(lp2 - bf_lse(lp2))
  Z <- cbind(Zs[[1]], Zs[[2]])
  lay <- rep(c("a", "b"), c(d1, d2))
  for (sm in c(0L, 3L)) {
    set.seed(1)
    p1 <- sample_block_factor(Z, levels = 1L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = "count")
    k1 <- vapply(p1$chains[[1]]$samples, function(s) bf_key(s[, 1]), "")
    fr1 <- as.numeric(table(factor(k1, levels = names(ex1)))) / length(k1)
    expect_lt(0.5 * sum(abs(fr1 - ex1)), 0.03)
    set.seed(2)
    p2 <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay, spike = "count")
    k2 <- vapply(p2$chains[[1]]$samples, function(s)
      paste0(bf_key(s[, 1]), if (any(s[, 2] >= 1e6)) "|up" else "|root"), "")
    fr2 <- as.numeric(table(factor(k2, levels = names(ex2)))) / length(k2)
    expect_lt(0.5 * sum(abs(fr2 - ex2)), 0.03)
  }
  expect_equal(p1$spike, "count")
  expect_gt(mean(vapply(p1$chains[[1]]$sample_loadings, function(m) mean(m == 0), numeric(1))), 0.05)
  expect_error(sample_block_factor(Z, layers = lay, spike = "other"), "count")
})

test_that("block_factor_loadings recovers loadings per layer and who is active", {
  set.seed(4)
  d <- 80L
  f <- matrix(rnorm(2 * 2 * d), 2)
  lam <- c(rep(0.9, 6), rep(-0.9, 2), rep(0.75, 6))   # block 1 with two flipped items
  b <- rep(1:2, c(8L, 6L))
  n <- length(b)
  mk <- function(cols, on) {
    l <- lam * on
    l * f[b, cols] + sqrt(1 - l^2) * matrix(rnorm(n * length(cols)), n)
  }
  # block 2 follows its factor in the first layer only
  Z <- cbind(mk(1:d, rep(1, n)), mk(d + 1:d, rep(c(1, 0), c(8L, 6L))))
  rownames(Z) <- paste0("i", seq_len(n))
  lay <- rep(c("a", "b"), each = d)
  i2 <- 9:14
  post <- sample_block_factor(Z, levels = 1L, sweeps = 200L, burnin = 100L, thin = 5L, layers = lay,
                              chains = 2L, spike = 0.5)
  expect_equal(dim(post$chains[[1]]$sample_loadings[[1]]), c(n, 2L))
  fl <- block_factor_loadings(post, labels = b, reference = cbind(lam, lam))
  expect_equal(dimnames(fl$loading), list(rownames(Z), c("a", "b")))
  # signed loadings, with the flipped items opposite to the rest of their block
  expect_lt(max(abs(fl$loading[1:8, "a"] - lam[1:8])), 0.15)
  expect_lt(max(abs(fl$loading[1:8, "b"] - lam[1:8])), 0.15)
  expect_lt(max(abs(fl$loading[i2, "a"] - 0.75)), 0.25)
  expect_true(all(fl$membership > 0.9))
  # block 2 is active in the first layer and mostly switched off in the second
  expect_true(all(fl$active[1:8, ] > 0.95))
  expect_true(all(fl$active[i2, "a"] > 0.95))
  expect_lt(mean(fl$active[i2, "b"]), 0.5)
  expect_lt(mean(fl$loading_sq[i2, "b"]), 0.1)
  # without the spike the same items keep a larger loading there
  set.seed(4)
  post0 <- sample_block_factor(Z, levels = 1L, sweeps = 200L, burnin = 100L, thin = 5L, layers = lay,
                               chains = 2L, spike = 0)
  fl0 <- block_factor_loadings(post0, labels = b)
  expect_true(all(fl0$active == 1 | is.na(fl0$active)))
  expect_gt(mean(fl0$loading_sq[i2, "b"]), mean(fl$loading_sq[i2, "b"]))
  # without a reference, signs are still consistent within a block
  f0 <- block_factor_loadings(post, labels = b)
  expect_equal(abs(f0$loading), abs(fl$loading))
  expect_true(all(sign(f0$loading[1:6, "a"]) == sign(f0$loading[1, "a"])))
  expect_true(all(sign(f0$loading[7:8, "a"]) == -sign(f0$loading[1, "a"])))
  # items left out, and one layer
  lab <- b; lab[n] <- NA
  expect_true(all(is.na(block_factor_loadings(post, labels = lab)$loading[n, ])))
  p1 <- sample_block_factor(Z[, 1:d], levels = 1L, sweeps = 40L, burnin = 20L)
  expect_equal(ncol(block_factor_loadings(p1)$loading), 1L)
  expect_error(block_factor_loadings(post, labels = b[-1]), "one entry per item")
})

test_that("the count prior keeps apart two blocks that are each active in a different layer", {
  # Blocks 1 and 3 are unrelated; block 1 exists in layer a only and block 3
  # in layer b only. With a fixed spike, merging them costs nothing.
  set.seed(3); d <- 50L; b <- rep(1:3, each = 15L)
  mk <- function(on) {
    f <- matrix(rnorm(3 * d), 3); l <- 0.8 * on[b]
    l * f[b, ] + sqrt(1 - l^2) * matrix(rnorm(45 * d), 45)
  }
  Z <- cbind(mk(c(1, 1, 0)), mk(c(0, 1, 1)))
  lay <- rep(c("a", "b"), each = d)
  fit <- function(sp) {
    set.seed(13)
    p <- sample_block_factor(Z, sweeps = 150L, burnin = 150L, thin = 5L, layers = lay, spike = sp)
    lab <- block_factor_labels(p, sample = "consensus")
    list(lab = lab, fl = block_factor_loadings(p, labels = lab))
  }
  cnt <- fit("count")
  expect_gt(partition_overlap(cnt$lab, b), 0.95)
  # each one-layer block is active in its own layer and mostly off in the other
  expect_gt(mean(cnt$fl$active[b == 1, "a"]), 0.9)
  expect_lt(mean(cnt$fl$active[b == 1, "b"]), 0.3)
  expect_gt(mean(cnt$fl$active[b == 3, "b"]), 0.9)
  expect_lt(mean(cnt$fl$active[b == 3, "a"]), 0.3)
  expect_gt(min(cnt$fl$active[b == 2, ]), 0.9)
  fixed <- fit(0.5)
  expect_lt(partition_overlap(fixed$lab, b), 0.8)
})

test_that("merges and splits inside a program match the enumerated posterior", {
  # Six items and two levels: three pairs under one parent is a likely state,
  # so sibling splits and merges (which change the parent's number of
  # children) carry real mass. Data are generated on the loading grid.
  skip_on_cran()
  G <- 2L; ag <- bf_grid(G); N <- 6L
  parts <- bf_rgs(N)
  lgrid <- as.matrix(expand.grid(rep(list(ag), N)))
  set.seed(21); d <- 150L
  g <- rnorm(d); f <- lapply(1:3, function(i) 0.5 * g + sqrt(0.75) * rnorm(d))
  X <- do.call(rbind, lapply(1:6, function(j) 0.5 * f[[(j + 1) %/% 2]] + sqrt(0.75) * rnorm(d)))
  Z <- X / sqrt(rowSums(X^2) / d)
  marg <- function(b, cy) {
    ll <- apply(lgrid, 1, function(l) { C <- outer(l, l) * cy[b, b]; diag(C) <- 1; bf_ldens(Z, C) })
    bf_lse(ll) - N * log(G)
  }
  st <- list(); kids <- integer(0)
  for (b in parts) {
    B <- max(b); sz <- tabulate(b, B); free <- which(sz >= 2L); nf <- length(free)
    pr <- -bf_tpart(N, B, sum(lgamma(sz + 1)))
    key <- function(ch) paste0(bf_key(b), "|", paste(as.integer(b %in% ch), collapse = ""))
    st[[key(integer(0))]] <- pr - bf_troot(nf, nf) + marg(b, diag(B)); kids <- c(kids, 0L)
    sets <- if (nf >= 2L) unlist(lapply(2:nf, function(k) utils::combn(free, k, simplify = FALSE)), recursive = FALSE) else list()
    for (ch in sets) {
      k <- length(ch)
      av <- as.matrix(expand.grid(rep(list(ag), k)))
      up <- apply(av, 1, function(a) {
        cy <- diag(B)
        for (x in 1:(k - 1)) for (y in (x + 1):k) cy[ch[x], ch[y]] <- cy[ch[y], ch[x]] <- a[x] * a[y]
        marg(b, cy)
      })
      st[[key(ch)]] <- pr - bf_troot(nf, nf - k) - bf_tpart(k, 1, lgamma(k + 1)) - k * log(G) + bf_lse(up)
      kids <- c(kids, k)
    }
  }
  lp <- unlist(st); ex <- exp(lp - bf_lse(lp))
  # the test is about states with a parent of two or of three children
  expect_gt(sum(ex[kids == 2L]), 0.2)
  expect_gt(sum(ex[kids == 3L]), 0.2)
  run <- function(...) {
    p <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 40000L, burnin = 200L, thin = 1L, ...)
    k <- vapply(p$chains[[1]]$samples, function(s)
      paste0(bf_key(s[, 1]), "|", paste(as.integer(s[, 2] >= 1e6), collapse = "")), "")
    list(fr = as.numeric(table(factor(k, levels = names(ex)))) / length(k), known = all(k %in% names(ex)),
         chain = p$chains[[1]])
  }
  set.seed(1); a <- run(merge_split = 5L)
  expect_true(a$known)
  expect_lt(0.5 * sum(abs(a$fr - ex)), 0.03)
  expect_equal(as.numeric(tapply(a$fr, kids, sum)), as.numeric(tapply(ex, kids, sum)), tolerance = 0.03)
  tr <- a$chain$trace
  expect_gt(sum(tr[, "split"]), 1000)
  expect_gt(sum(tr[, "merge"]), 1000)
  expect_gt(sum(tr[, "reshuffle"]), 1000)
})

test_that("the log-probability trace matches a dense calculation", {
  set.seed(3); N <- 60L; d <- 40L
  top <- rnorm(d); prog <- lapply(1:3, function(i) 0.7 * top + sqrt(0.51) * rnorm(d))
  mods <- lapply(1:6, function(i) 0.8 * prog[[(i + 1) %/% 2]] + 0.6 * rnorm(d))
  Z <- t(sapply(1:N, function(j) { m <- (j - 1) %% 8 + 1; if (m > 6) rnorm(d) else 0.8 * mods[[m]] + 0.6 * rnorm(d) }))
  Zs <- Z / sqrt(rowSums(Z^2) / d)
  G <- 10L
  dense <- function(ch, L) {
    lam <- as.numeric(ch$loadings); g0 <- ch$blocks
    # every item as a combination of independent unit noises
    node <- function(h, g) {
      own <- stats::setNames(1, paste(h, g))
      par <- if (h < L) ch$levels[[h]]$parent[g] else NA
      if (is.na(par)) return(own)
      a <- ch$levels[[h]]$a[g]
      c(a * node(h + 1L, par), sqrt(1 - a^2) * own)
    }
    rows <- lapply(seq_len(N), function(j) c(lam[j] * node(1L, g0[j]), stats::setNames(sqrt(1 - lam[j]^2), paste("e", j))))
    keys <- unique(unlist(lapply(rows, names)))
    A <- matrix(0, N, length(keys), dimnames = list(NULL, keys))
    for (j in seq_len(N)) A[j, names(rows[[j]])] <- rows[[j]]
    ll <- bf_ldens(Zs, A %*% t(A))
    # priors: the partition and the root indicators of every level, and one
    # grid point per loading
    pr <- -N * log(G); memb <- g0
    for (h in seq_len(L)) {
      sz <- as.integer(table(memb))
      ids <- as.integer(names(table(memb)))
      par <- if (h < L) ch$levels[[h]]$parent[ids] else rep(NA_integer_, length(ids))
      pr <- pr - bf_tpart(sum(sz), length(sz), sum(lgamma(sz + 1)))
      if (h < L) pr <- pr - bf_troot(sum(sz >= 2L), sum(sz >= 2L & is.na(par))) - sum(!is.na(par)) * log(G)
      memb <- par[!is.na(par)]
      if (!length(memb)) break
    }
    c(ll, pr)
  }
  for (L in c(1L, 3L)) {
    set.seed(L)
    p <- sample_block_factor(Z, levels = L, grid = G, sweeps = 60L, burnin = 40L, thin = 10L)
    ch <- p$chains[[1]]
    expect_equal(colnames(ch$log_prob), c("log_lik", "log_prior"))
    expect_equal(nrow(ch$log_prob), 100L)
    expect_equal(as.numeric(ch$log_prob[100L, ]), dense(ch, L), tolerance = 1e-8)
  }
  # a hierarchy formed, so the check covers parents
  expect_gt(sum(!is.na(ch$levels[[1]]$parent[ch$levels[[1]]$alive])), 1)
})

test_that("merges, splits and reshuffles across programs leave the posterior unchanged", {
  # Two programs of three small blocks: enumeration cannot reach this, so
  # compare the sampler with the moves on and off, over the numbers of
  # blocks, of blocks with a parent and of programs.
  skip_on_cran()
  set.seed(31); d <- 60L
  g <- matrix(rnorm(2 * d), 2, d)
  f <- 0.75 * g[rep(1:2, each = 3), ] + sqrt(1 - 0.75^2) * matrix(rnorm(6 * d), 6, d)
  b <- rep(1:6, each = 3)
  X <- 0.6 * f[b, ] + 0.8 * matrix(rnorm(length(b) * d), length(b), d)
  run <- function(ms, seed) {
    set.seed(seed)
    p <- sample_block_factor(X, levels = 2L, grid = 4L, sweeps = 40000L, burnin = 500L, thin = 2L, merge_split = ms)
    ch <- p$chains[[1]]
    keys <- vapply(ch$samples, function(m) {
      sz <- table(m[, 1]); up <- m[, 2] >= 1e6
      paste(length(sz), sum(sz >= 2), length(unique(m[up, 2])), length(unique(m[up, 1])), sep = "/")
    }, "")
    list(keys = keys, moves = colSums(ch$trace[, c("split", "merge", "reshuffle")]),
         two = mean(vapply(ch$samples, function(m) length(unique(m[m[, 2] >= 1e6, 2])) >= 2L, TRUE)))
  }
  off <- run(0L, 1); off2 <- run(0L, 2); on <- run(c(10L, 10L), 3)
  expect_equal(unname(off$moves), c(0, 0, 0))
  expect_true(all(on$moves > 1000))
  lev <- unique(c(off$keys, off2$keys, on$keys))
  fq <- function(r) as.numeric(table(factor(r$keys, lev))) / length(r$keys)
  tv <- function(x, y) 0.5 * sum(abs(fq(x) - fq(y)))
  noise <- tv(off, off2)
  expect_lt(tv(off, on), noise + 0.04)
  expect_lt(tv(off2, on), noise + 0.04)
  # states with two programs carry mass, and the same mass
  expect_gt(off$two, 0.03)
  expect_equal(on$two, off$two, tolerance = 0.03)
})
