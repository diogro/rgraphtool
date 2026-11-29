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
  p <- sample_block_factor(X, sweeps = 40L, burnin = 40L, chains = 2L)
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
                              merge_split = sm, layers = lay)
    k1 <- vapply(p1$chains[[1]]$samples, function(s) bf_key(s[, 1]), "")
    fr1 <- as.numeric(table(factor(k1, levels = names(ex1)))) / length(k1)
    expect_lt(0.5 * sum(abs(fr1 - ex1)), 0.03)
    set.seed(2)
    p2 <- sample_block_factor(Z, levels = 2L, grid = G, sweeps = 30000L, burnin = 100L, thin = 1L,
                              merge_split = sm, layers = lay)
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

test_that("block_factor_loadings recovers loadings per layer with a low noise floor", {
  set.seed(4)
  d <- 60L
  f <- matrix(rnorm(2 * 2 * d), 2)
  lam <- c(rep(0.9, 6), rep(-0.9, 2), rep(0.5, 4))   # block 1 with two flipped items; block 2 weaker
  b <- rep(1:2, c(8L, 4L))
  mk <- function(cols, on) {
    l <- lam * on
    l * f[b, cols] + sqrt(1 - l^2) * matrix(rnorm(12L * length(cols)), 12L)
  }
  # block 2 follows its factor in the first layer only
  Z <- cbind(mk(1:d, rep(1, 12)), mk(d + 1:d, rep(c(1, 0), c(8L, 4L))))
  rownames(Z) <- paste0("i", 1:12)
  lay <- rep(c("a", "b"), each = d)
  post <- sample_block_factor(Z, levels = 1L, sweeps = 200L, burnin = 100L, thin = 5L, layers = lay,
                              chains = 2L)
  expect_equal(dim(post$chains[[1]]$sample_loadings[[1]]), c(12L, 2L))
  fl <- block_factor_loadings(post, labels = b, reference = cbind(lam, lam))
  expect_equal(dimnames(fl$loading), list(rownames(Z), c("a", "b")))
  # signed loadings, with the flipped items opposite to the rest of their block
  expect_lt(max(abs(fl$loading[1:8, "a"] - lam[1:8])), 0.15)
  expect_lt(max(abs(fl$loading[1:8, "b"] - lam[1:8])), 0.15)
  expect_lt(max(abs(fl$loading[9:12, "a"] - 0.5)), 0.3)
  # block 2 in the layer where it follows nothing: well below the share of
  # variance on the first principal component of the same four items
  pc1 <- svd(Z[9:12, lay == "b"] - rowMeans(Z[9:12, lay == "b"]))$d
  expect_lt(mean(fl$loading_sq[9:12, "b"]), 0.15)
  expect_lt(mean(fl$loading_sq[9:12, "b"]), 0.5 * pc1[1]^2 / sum(pc1^2))
  expect_gt(mean(fl$loading_sq[9:12, "a"]), mean(fl$loading_sq[9:12, "b"]) + 0.05)
  expect_true(all(fl$membership[1:8] > 0.9))
  # without a reference, signs are still consistent within a block
  f0 <- block_factor_loadings(post, labels = b)
  expect_equal(abs(f0$loading), abs(fl$loading))
  expect_true(all(sign(f0$loading[1:6, "a"]) == sign(f0$loading[1, "a"])))
  expect_true(all(sign(f0$loading[7:8, "a"]) == -sign(f0$loading[1, "a"])))
  # items left out, and one layer
  lab <- b; lab[12] <- NA
  expect_true(all(is.na(block_factor_loadings(post, labels = lab)$loading[12, ])))
  p1 <- sample_block_factor(Z[, 1:d], levels = 1L, sweeps = 40L, burnin = 20L)
  expect_equal(ncol(block_factor_loadings(p1)$loading), 1L)
  expect_error(block_factor_loadings(post, labels = b[-1]), "one entry per item")
})
