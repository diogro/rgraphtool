# The moves of reconstruct_dynamics() that graph-tool has and the sampler
# lacked: proposals of a value already in use (pold), the sweeps over the
# values in use, and the exchanges of dyad states (replace and swap). Each
# case is small enough to enumerate every state on a coarse grid (weights,
# node parameters and, in one case, partitions), and the sampler must
# reproduce the enumerated posterior to within the sampling noise.
.vm_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.vm_canon <- function(b) paste(match(b, unique(b)), collapse = "")

# Every state of a model with N nodes: the weight of each dyad (0 or one of
# wvals), the node parameter of each node (one of tvals) and, with the SBM,
# the partition. Returns the posterior p, named by state, the classes of the
# states by number of edges, of distinct weights, of distinct node parameters
# and of blocks, the state with no edges, and a function that names a state.
.vm_enumerate <- function(N, directed, ctor, s, wvals, tvals, sbm, ...) {
  dy <- if (directed) {
    d <- as.matrix(expand.grid(seq_len(N), seq_len(N)))
    d[d[, 1L] != d[, 2L], , drop = FALSE]
  } else {
    t(utils::combn(N, 2L))
  }
  dkey <- function(a, b) if (directed) paste(a, b) else paste(pmin(a, b), pmax(a, b))
  dyk <- dkey(dy[, 1L], dy[, 2L])
  # One state from the constructor; the others set its edges, weights, node
  # parameters and partition, which is all the description length reads.
  st <- ctor(s, graph = graph_create(N, directed = directed), x = wvals[1L], sbm = sbm,
             nested = FALSE, blocks = rep(1L, N), ...)
  start <- st
  parts <- if (sbm) .vm_partitions(N) else list(rep(1L, N))
  tg <- as.matrix(expand.grid(rep(list(tvals), N)))
  masks <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), nrow(dy))))
  keys <- cls <- character(0)
  S <- numeric(0)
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
          keys[length(keys) + 1L] <- paste(paste(w, collapse = ","),
                                           paste(tg[ti, ], collapse = ","),
                                           .vm_canon(b), sep = "|")
          cls[length(cls) + 1L] <- paste(E, length(unique(w[w != 0])),
                                         length(unique(tg[ti, ])), length(unique(b)))
          S[length(S) + 1L] <- dynamics_description_length(st)
        }
      }
    }
  }
  # the last state (every dyad an edge), built by the constructor instead
  g <- graph_add_edges(graph_create(N, directed = directed), dy)
  full <- ctor(s, graph = g, x = 1, sbm = sbm, nested = FALSE, blocks = st$bs[[1L]], ...)
  full$x <- st$x[match(dkey(full$edges[, 1L], full$edges[, 2L]), dyk)]
  full$theta[] <- st$theta
  expect_equal(dynamics_description_length(full), S[length(S)], tolerance = 1e-10)
  p <- exp(-(S - min(S)))
  p <- p / sum(p)
  names(p) <- keys
  key <- function(st) {
    w <- numeric(nrow(dy))
    if (nrow(st$edges)) w[match(dkey(st$edges[, 1L], st$edges[, 2L]), dyk)] <- st$x
    paste(paste(w, collapse = ","), paste(as.numeric(st$theta), collapse = ","),
          .vm_canon(st$bs[[1L]]), sep = "|")
  }
  list(p = p, cls = cls, key = key, start = start)
}

# One sweep per call, from the empty graph. Returns the total variation
# between the sampled and the enumerated distribution over the states (tv)
# and over their classes (tv_cls), the number of samples outside the
# enumerated states, and the largest difference between the entropy the
# sampler reports and the description length of the state it returns.
.vm_sample <- function(ec, n, seed, ...) {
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
.vm_spins <- function(N, M, flip, seed) {
  set.seed(seed)
  z <- sample(c(-1, 1), M, TRUE)
  s <- matrix(rep(z, each = N), N, M)
  for (i in seq_len(N)) {
    j <- sample(M, flip)
    s[i, j] <- -s[i, j]
  }
  s
}
# N spin time series on a directed ring
.vm_series <- function(N, M, seed) {
  set.seed(seed)
  s <- matrix(0, N, M)
  s[, 1L] <- sample(c(-1, 1), N, TRUE)
  for (t in 2:M) {
    h <- 0.8 * s[c(N, seq_len(N - 1L)), t - 1L]
    s[, t] <- ifelse(stats::runif(N) < 1 / (1 + exp(-2 * h)), 1, -1)
  }
  s
}

.vm_expect <- function(r, tv, tv_cls) {
  expect_identical(r$outside, 0L)
  expect_lt(r$err, 1e-8)
  expect_lt(r$tv, tv)
  expect_lt(r$tv_cls, tv_cls)
}

test_that("old-value proposals and value sweeps sample the enumerated posterior", {
  # xdist and tdist on: four weight values, three node parameter values,
  # 3375 states. The limits are about 1.3 times the largest value in eight
  # seeds (the states are many, so the noise of tv is large: 0.06 to 0.08
  # at pold = 0.5). Without the proposal probabilities of an old value in
  # the acceptance, both are 0.33 at pold = 0.5 and 0.66 at pold = 0.9.
  ec <- .vm_enumerate(3L, FALSE, pseudo_ising_block_state, .vm_spins(3L, 8L, 1L, 1L),
                      wvals = c(-1, -0.5, 0.5, 1), tvals = c(-0.5, 0, 0.5), sbm = FALSE,
                      x_range = c(-1, 1), theta_range = c(-0.5, 0.5),
                      xdelta = 0.5, tdelta = 0.5, xl1 = 0, tl1 = 1)
  expect_true(ec$start$default_prior$xdist && all(ec$start$default_prior$tdist))
  .vm_expect(.vm_sample(ec, 12000L, 1L, w_step = 1, t_step = 1), 0.095, 0.035)
  .vm_expect(.vm_sample(ec, 8000L, 2L, w_step = 1, t_step = 1, pold = 0), 0.115, 0.045)
  .vm_expect(.vm_sample(ec, 8000L, 3L, w_step = 1, t_step = 1, pold = 0.9), 0.125, 0.06)
  expect_error(reconstruct_dynamics(ec$start, nsamples = 1L, pold = 1.5), "pold")
})

test_that("the value moves sample the enumerated posterior with the SBM", {
  # two weight values, three node parameter values and the five partitions
  # of three nodes: 3645 states. With the number of values in use not
  # updated in the reverse probability of a deletion, tv is 0.15 and
  # tv_cls 0.12.
  ec <- .vm_enumerate(3L, FALSE, pseudo_ising_block_state, .vm_spins(3L, 8L, 1L, 1L),
                      wvals = c(-1, 1), tvals = c(-0.5, 0, 0.5), sbm = TRUE,
                      x_range = c(-1, 1), theta_range = c(-0.5, 0.5),
                      xdelta = 1, tdelta = 0.5, xl1 = 0, tl1 = 1)
  .vm_expect(.vm_sample(ec, 10000L, 4L, w_step = 2, t_step = 1), 0.115, 0.085)
})

test_that("replace and swap moves sample the enumerated posterior, undirected", {
  # four nodes whose three perfect matchings have a posterior probability of
  # 0.26 each, so that two edges without a common node are often there to
  # be swapped: 729 states. With the exchanges accepted on half their
  # change of description length, tv is 0.08 here and 0.045 and 0.13 in
  # the directed cases below.
  ec <- .vm_enumerate(4L, FALSE, pseudo_ising_block_state, .vm_spins(4L, 10L, 1L, 2L),
                      wvals = c(-1, 1), tvals = 0, sbm = FALSE,
                      x_range = c(-1, 1), xdelta = 1, xl1 = 0, tl1 = 1)
  .vm_expect(.vm_sample(ec, 7000L, 5L, w_step = 2, t_step = 0), 0.055, 0.025)
})

test_that("replace and swap moves sample the enumerated posterior, directed", {
  # replace, with two weight values so that two edges into a node can also
  # exchange their weights: three nodes, 729 states
  ec <- .vm_enumerate(3L, TRUE, ising_glauber_block_state, .vm_series(3L, 10L, 1L),
                      wvals = c(-1, 1), tvals = 0, sbm = FALSE,
                      x_range = c(-1, 1), xdelta = 1, xl1 = 0, tl1 = 1)
  .vm_expect(.vm_sample(ec, 6000L, 6L, w_step = 2, t_step = 0), 0.03, 0.025)
  # swap needs four nodes: one weight value, the 4096 directed graphs
  ec <- .vm_enumerate(4L, TRUE, ising_glauber_block_state, .vm_series(4L, 12L, 1L),
                      wvals = 1, tvals = 0, sbm = FALSE,
                      x_range = c(0.5, 1.5), xdelta = 1, xl1 = 0, tl1 = 1)
  .vm_expect(.vm_sample(ec, 7000L, 7L, w_step = 1, t_step = 0), 0.1, 0.03)
})
