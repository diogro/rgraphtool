# The bisection sampler of reconstruct_dynamics(bisection = TRUE)
# (graph-tool's BisectionSampler): a new value of a weight or a node parameter is drawn from
# an approximation of its conditional distribution, an added edge draws its
# weight from it, and a value in use is the one nearest to such a draw (pxu,
# ptu). Each case is small enough to enumerate every state on a coarse grid,
# and the sampler must reproduce the enumerated posterior to within the
# sampling noise. The limits are about 1.3 times the largest value in eight
# seeds; the values a wrong acceptance gives are next to each case.
.bs_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.bs_canon <- function(b) paste(match(b, unique(b)), collapse = "")

# Every state of a model with N nodes: the weight of each dyad (0 or one of
# wvals), the node parameters of each node (tvals: the values of one
# parameter, or a list with the values of each) and, with the SBM, the
# partition. Returns the posterior p, named by state, the classes of the
# states (number of edges, of distinct weights, of distinct values of the
# first node parameter, of blocks), the state with no edges, and a function
# that names a state.
.bs_enumerate <- function(N, directed, ctor, s, wvals, tvals, sbm, self_loops = FALSE, ...) {
  dy <- if (directed) {
    d <- as.matrix(expand.grid(seq_len(N), seq_len(N)))
    if (self_loops) d else d[d[, 1L] != d[, 2L], , drop = FALSE]
  } else {
    t(utils::combn(N, 2L))
  }
  dkey <- function(a, b) if (directed) paste(a, b) else paste(pmin(a, b), pmax(a, b))
  dyk <- dkey(dy[, 1L], dy[, 2L])
  if (!is.list(tvals)) tvals <- list(tvals)
  # One state from the constructor; the others set its edges, weights, node
  # parameters and partition, which is all the description length reads.
  st <- ctor(s, graph = graph_create(N, directed = directed), x = wvals[1L], sbm = sbm,
             nested = FALSE, blocks = rep(1L, N), ...)
  start <- st
  parts <- if (sbm) .bs_partitions(N) else list(rep(1L, N))
  tg <- as.matrix(expand.grid(unlist(lapply(tvals, function(v) rep(list(v), N)),
                                     recursive = FALSE)))
  masks <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), nrow(dy))))
  n_st <- sum(length(wvals)^rowSums(masks)) * length(parts) * nrow(tg)
  keys <- cls <- character(n_st)
  S <- numeric(n_st)
  ii <- 0L
  for (mi in seq_len(nrow(masks))) {
    mask <- masks[mi, ]
    E <- sum(mask)
    st$edges <- matrix(as.integer(dy[mask, , drop = FALSE]), ncol = 2L,
                       dimnames = list(NULL, c("source", "target")))
    wg <- if (E) as.matrix(expand.grid(rep(list(wvals), E))) else matrix(0, 1L, 0L)
    for (b in parts) {
      st$bs <- list(as.integer(b))
      for (wi in seq_len(nrow(wg))) {
        w <- numeric(nrow(dy))
        w[mask] <- wg[wi, ]
        st$x <- as.numeric(wg[wi, ])
        for (ti in seq_len(nrow(tg))) {
          st$theta[] <- tg[ti, ]
          ii <- ii + 1L
          keys[ii] <- paste(paste(w, collapse = ","), paste(tg[ti, ], collapse = ","),
                            .bs_canon(b), sep = "|")
          cls[ii] <- paste(E, length(unique(w[w != 0])),
                           length(unique(tg[ti, seq_len(N)])), length(unique(b)))
          S[ii] <- dynamics_description_length(st)
        }
      }
    }
  }
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- keys
  key <- function(st) {
    w <- numeric(nrow(dy))
    if (nrow(st$edges)) w[match(dkey(st$edges[, 1L], st$edges[, 2L]), dyk)] <- st$x
    paste(paste(w, collapse = ","), paste(as.numeric(st$theta), collapse = ","),
          .bs_canon(st$bs[[1L]]), sep = "|")
  }
  list(p = p, cls = cls, key = key, start = start)
}

# One sweep per call, from the empty graph. Returns the total variation
# between the sampled and the enumerated distribution over the states (tv)
# and over their classes (tv_cls), the number of samples outside the
# enumerated states, and the largest difference between the entropy the
# sampler reports and the description length of the state it returns.
.bs_sample <- function(ec, n, seed, ...) {
  set.seed(seed)
  st <- ec$start
  ks <- character(n)
  err <- 0
  for (i in seq_len(n)) {
    r <- reconstruct_dynamics(st, niter = 0L, nsamples = 1L, burnin = 0L, thin = 1L,
                              beta = 1, ...)
    st <- r$state
    ks[i] <- ec$key(st)
    if (i %% 500L == 0L) err <- max(err, abs(r$entropy - dynamics_description_length(st)))
  }
  emp <- as.numeric(table(factor(ks, levels = names(ec$p)))) / n
  list(tv = 0.5 * sum(abs(emp - ec$p)),
       tv_cls = 0.5 * sum(abs(tapply(emp, ec$cls, sum) - tapply(ec$p, ec$cls, sum))),
       outside = sum(!ks %in% names(ec$p)), err = err)
}

# N spin series that follow a common one, each with `flip` entries reversed
.bs_spins <- function(N, M, flip, seed = 1L) {
  set.seed(seed)
  z <- sample(c(-1, 1), M, TRUE)
  s <- matrix(rep(z, each = N), N, M)
  for (i in seq_len(N)) {
    j <- sample(M, flip)
    s[i, j] <- -s[i, j]
  }
  s
}

.bs_expect <- function(r, tv, tv_cls) {
  expect_identical(r$outside, 0L)
  expect_lt(r$err, 1e-8)
  expect_lt(r$tv, tv)
  expect_lt(r$tv_cls, tv_cls)
}

test_that("new values from the bisection sampler match enumeration, no histogram prior", {
  # xdist and tdist off: four weight values, three node parameter values,
  # 3375 states. With the reverse probability of a new value left out of
  # the acceptance, tv and tv_cls are 0.15 and 0.08 for the weights and
  # 0.27 and 0.06 for the node parameters; with the probability of the
  # weight of an added edge taken as uniform, 0.18 and 0.13.
  ec <- .bs_enumerate(3L, FALSE, pseudo_ising_block_state, .bs_spins(3L, 8L, 1L),
                      wvals = c(-1, -0.5, 0.5, 1), tvals = c(-0.5, 0, 0.5), sbm = FALSE,
                      x_range = c(-1, 1), theta_range = c(-0.5, 0.5),
                      xdelta = 0.5, tdelta = 0.5, xl1 = 1, tl1 = 1,
                      disable_xdist = TRUE, disable_tdist = TRUE)
  expect_false(ec$start$default_prior$xdist || any(ec$start$default_prior$tdist))
  .bs_expect(.bs_sample(ec, 5000L, 1L, bisection = TRUE, w_step = 1, t_step = 1), 0.15, 0.03)
  expect_error(reconstruct_dynamics(ec$start, nsamples = 1L, bisection = TRUE, pxu = -0.1), "pxu")
  expect_error(reconstruct_dynamics(ec$start, nsamples = 1L, bisection = TRUE, ptu = 2), "ptu")
  expect_error(reconstruct_dynamics(ec$start, nsamples = 1L, bisection = NA), "bisection")
  # the default builds no sampler, and pxu and ptu do nothing without it
  r0 <- reconstruct_dynamics(ec$start, niter = 0L, nsamples = 5L, burnin = 0L, beta = 1)
  expect_identical(r0$nbisect, 0)
  r1 <- reconstruct_dynamics(ec$start, niter = 0L, nsamples = 5L, burnin = 0L, beta = 1,
                             bisection = TRUE)
  expect_gt(r1$nbisect, 0)
  expect_warning(reconstruct_dynamics(ec$start, niter = 0L, nsamples = 1L, pxu = 0.5),
                 "bisection = TRUE")
})

test_that("the bisection sampler matches enumeration with bounds off the grid", {
  # xdist and tdist on; the weights and the node parameters may reach
  # 0.99, so the draws beyond 0.75 are moved to the last grid value, 0.5.
  # 729 states. If the last grid value does not take those draws, tv and
  # tv_cls are 0.09 to 0.10 and 0.06.
  ec <- .bs_enumerate(3L, FALSE, pseudo_ising_block_state, .bs_spins(3L, 8L, 1L),
                      wvals = c(-0.5, 0.5), tvals = c(-0.5, 0, 0.5), sbm = FALSE,
                      x_range = c(-0.99, 0.99), theta_range = c(-0.99, 0.99),
                      xdelta = 0.5, tdelta = 0.5, xl1 = 0, tl1 = 1)
  .bs_expect(.bs_sample(ec, 5000L, 2L, bisection = TRUE, w_step = 1, t_step = 1), 0.085, 0.033)
})

test_that("the search range of the bisection sampler is extended, unbounded weights", {
  # no bounds on the weights, xdist off, enumerated up to |w| = 2.5: 1331
  # states. With the probability of the weight of an added edge taken as
  # uniform, tv and tv_cls are both 0.13.
  ec <- .bs_enumerate(3L, FALSE, pseudo_ising_block_state, .bs_spins(3L, 16L, 2L),
                      wvals = c(-5:-1, 1:5) * 0.5, tvals = 0, sbm = FALSE,
                      xdelta = 0.5, xl1 = 1, tl1 = 1,
                      disable_xdist = TRUE, disable_tdist = TRUE)
  r <- .bs_sample(ec, 4000L, 3L, bisection = TRUE, w_step = 1, t_step = 0)
  expect_lte(r$outside, 1L)
  r$outside <- 0L
  .bs_expect(r, 0.04, 0.024)
})

test_that("values in use nearest to a draw match enumeration (pxu, ptu)", {
  # one node against the other two, so that weights of both signs are in
  # use and the value nearest to a draw is seldom a uniform choice: eight
  # weight values, 729 states. With the nearest value of an added edge
  # counted as a uniform draw, tv and tv_cls are 0.06 and 0.04.
  ec <- .bs_enumerate(3L, FALSE, pseudo_ising_block_state,
                      .bs_spins(3L, 12L, 2L) * c(1, 1, -1),
                      wvals = c(-4:-1, 1:4) * 0.5, tvals = 0, sbm = FALSE,
                      x_range = c(-2, 2), xdelta = 0.5, xl1 = 0, tl1 = 1)
  .bs_expect(.bs_sample(ec, 5000L, 4L, bisection = TRUE, w_step = 1, t_step = 0, pxu = 0), 0.053, 0.025)
  # unbounded node parameters under tdist, enumerated from -4 to 3: 13824
  # states. With the reverse probability of a nearest value computed in the
  # set of values before the move, tv and tv_cls are 0.09 to 0.10 and 0.07;
  # with the number of values in use not updated in the reverse probability
  # of a deletion, 0.12 to 0.14 and 0.11 to 0.13.
  ec <- .bs_enumerate(3L, FALSE, pseudo_ising_block_state, .bs_spins(3L, 16L, 5L),
                      wvals = c(-0.5, 0.5), tvals = -4:3, sbm = FALSE,
                      x_range = c(-0.5, 0.5), xdelta = 0.5, tdelta = 1, xl1 = 0, tl1 = 1)
  r <- .bs_sample(ec, 4000L, 5L, bisection = TRUE, w_step = 1, t_step = 1)
  expect_lte(r$outside, 1L)
  r$outside <- 0L
  .bs_expect(r, 0.056, 0.033)
})

test_that("the bisection sampler matches enumeration for normal models and the SBM", {
  # pseudo-normal, two node parameters each, with the SBM: 8640 states
  set.seed(1)
  z <- stats::rnorm(12L)
  s <- t(vapply(1:3, function(i) 0.6 * z * (if (i %% 2L) 1 else -1) +
                  stats::rnorm(12L, sd = 0.8) + 0.2, numeric(12L)))
  ec <- .bs_enumerate(3L, FALSE, pseudo_normal_block_state, s,
                      wvals = c(-0.5, 0.5), tvals = list(c(-0.5, 0), c(0, 0.5)), sbm = TRUE,
                      x_range = c(-0.5, 0.5), theta_range = list(c(-0.5, 0), c(0, 0.5)),
                      xdelta = 0.5, tdelta = c(0.5, 0.5), xl1 = 0, tl1 = c(1, 1))
  .bs_expect(.bs_sample(ec, 4000L, 6L, bisection = TRUE, w_step = 1, t_step = 1), 0.13, 0.047)
  # linear normal, directed with self-loops: 729 states
  set.seed(1)
  s <- matrix(0, 2L, 12L)
  s[, 1L] <- stats::rnorm(2L)
  for (t in 2:12) {
    s[, t] <- s[, t - 1L] + 0.5 * s[2:1, t - 1L] - 0.5 * s[, t - 1L] + stats::rnorm(2L, sd = 0.7)
  }
  ec <- .bs_enumerate(2L, TRUE, linear_normal_block_state, s,
                      wvals = c(-0.5, 0.5), tvals = c(-0.5, 0, 0.5), sbm = FALSE,
                      self_loops = TRUE, x_range = c(-0.5, 0.5), theta_range = c(-0.5, 0.5),
                      xdelta = 0.5, tdelta = 0.5, xl1 = 0, tl1 = 1)
  .bs_expect(.bs_sample(ec, 4000L, 7L, bisection = TRUE, w_step = 1, t_step = 1, pold = 0.9), 0.105, 0.065)
})
