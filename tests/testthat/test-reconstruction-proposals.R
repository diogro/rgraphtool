# Merge-split partition moves and SBM-informed edge proposals of the
# reconstruction samplers (reconstruct_network(), infer_triadic_closure())
# against exact enumeration of every (multiplicity vector, hierarchy).

.rp_set_partitions <- function(n) {
  out <- list()
  rec <- function(v) {
    if (length(v) == n) { out[[length(out) + 1L]] <<- v; return(invisible()) }
    for (k in seq_len(max(v) + 1L)) rec(c(v, k))
  }
  rec(1L)
  out
}
.rp_canon <- function(b) paste(match(b, unique(b)), collapse = "")
.rp_hkey <- function(bs) paste(vapply(bs, .rp_canon, ""), collapse = "|")
# every flat partition, or every two-level hierarchy, with type-pure groups
.rp_hierarchies <- function(N, nested, vtype = NULL) {
  pure <- function(b, t) all(tapply(t, b, function(x) length(unique(x))) == 1L)
  H <- list()
  for (b0 in .rp_set_partitions(N)) {
    if (!is.null(vtype) && !pure(b0, vtype)) next
    if (!nested) { H[[length(H) + 1L]] <- list(b0); next }
    gt <- if (!is.null(vtype)) vtype[match(seq_len(max(b0)), b0)] else NULL
    for (b1 in .rp_set_partitions(max(b0))) {
      if (!is.null(gt) && !pure(b1, gt)) next
      H[[length(H) + 1L]] <- list(b0, b1)
    }
  }
  H
}
.rp_dyads <- function(st) {
  N <- st$n_vertices
  d <- as.matrix(expand.grid(u = seq_len(N), v = seq_len(N)))
  if (!st$directed) d <- d[d[, 1L] <= d[, 2L], , drop = FALSE]
  if (!st$self_loops) d <- d[d[, 1L] != d[, 2L], , drop = FALSE]
  if (length(st$vtype)) d <- d[st$vtype[d[, 1L]] != st$vtype[d[, 2L]], , drop = FALSE]
  storage.mode(d) <- "integer"
  unname(d[order(d[, 1L], d[, 2L]), , drop = FALSE])
}
# exact posterior over (multiplicities with total <= Emax, hierarchy)
.rp_exact <- function(st, Emax, nested, vtype = NULL) {
  dy <- .rp_dyads(st)
  W <- as.matrix(expand.grid(rep(list(0:Emax), nrow(dy))))
  W <- W[rowSums(W) <= Emax, , drop = FALSE]
  H <- .rp_hierarchies(st$n_vertices, nested, vtype)
  S <- matrix(NA_real_, nrow(W), length(H))
  for (j in seq_along(H)) for (i in seq_len(nrow(W))) {
    s <- st
    k <- W[i, ] > 0L
    s$latent_edges <- dy[k, , drop = FALSE]
    s$latent_weights <- as.integer(W[i, k])
    s$bs <- H[[j]]
    S[i, j] <- uncertain_description_length(s)
  }
  P <- exp(-(S - min(S)))
  P <- P / sum(P)
  list(dy = dy, part = stats::setNames(colSums(P), vapply(H, .rp_hkey, "")),
       edge = colSums(rowSums(P) * (W > 0L)), weight = colSums(rowSums(P) * W),
       shell = sum(P[rowSums(W) == Emax, ]))
}
.rp_compare <- function(ex, rec, directed) {
  keys <- vapply(rec$partitions, .rp_hkey, "")
  emp <- as.numeric(table(factor(keys, levels = names(ex$part)))) / length(keys)
  kk <- function(a, b) if (directed) paste(a, b) else paste(pmin(a, b), pmax(a, b))
  i <- match(kk(ex$dy[, 1L], ex$dy[, 2L]), kk(rec$edges$from, rec$edges$to))
  list(tv = 0.5 * sum(abs(emp - ex$part)), outside = mean(!keys %in% names(ex$part)),
       edge = max(abs(ifelse(is.na(i), 0, rec$edges$prob[i]) - ex$edge)),
       weight = max(abs(ifelse(is.na(i), 0, rec$edges$mean_weight[i]) - ex$weight)))
}
.rp_ec <- function(st, aE = 1.5) set_edge_count_prior(st, "poisson", aE = aE)

test_that("merge-split moves sample the exact partition posterior of a fixed latent graph", {
  e4 <- rbind(c(1, 2), c(2, 3), c(3, 4), c(1, 3))
  w4 <- c(2L, 1L, 1L, 1L)
  eb <- rbind(c(1, 3), c(1, 4), c(2, 4), c(2, 5), c(1, 5))
  wb <- c(2L, 1L, 1L, 1L, 1L)
  cases <- list(
    list(N = 4L, e = e4, w = w4, dir = FALSE, nested = FALSE, dc = FALSE, type = NULL),
    list(N = 4L, e = e4, w = w4, dir = FALSE, nested = TRUE, dc = TRUE, type = NULL),
    list(N = 4L, e = e4, w = w4, dir = TRUE, nested = TRUE, dc = FALSE, type = NULL),
    list(N = 4L, e = e4, w = w4, dir = TRUE, nested = FALSE, dc = TRUE, type = NULL),
    list(N = 5L, e = eb, w = wb, dir = FALSE, nested = FALSE, dc = TRUE, type = c(0, 0, 1, 1, 1)),
    list(N = 5L, e = eb, w = wb, dir = FALSE, nested = TRUE, dc = FALSE, type = c(0, 0, 1, 1, 1))
  )
  for (k in seq_along(cases)) {
    x <- cases[[k]]
    g <- graph_add_edges(graph_create(x$N, directed = x$dir), x$e)
    st <- uncertain_block_state(g, q = rep(0.6, nrow(x$e)), q_default = 0.1, nested = x$nested,
                                degree_corrected = x$dc, latent_weights = x$w, type = x$type)
    H <- .rp_hierarchies(x$N, x$nested, x$type)
    S <- vapply(H, function(h) { s <- st; s$bs <- h; uncertain_description_length(s) }, 0)
    p <- exp(-(S - min(S)))
    p <- p / sum(p)
    names(p) <- vapply(H, .rp_hkey, "")
    st$bs <- H[[1L]]
    set.seed(100L + k)
    rec <- reconstruct_network(st, nsamples = 20000L, burnin = 200L, pedges = 0, d = 0.3,
                               init_sbm = FALSE, collect_partitions = TRUE)
    keys <- vapply(rec$partitions, .rp_hkey, "")
    emp <- as.numeric(table(factor(keys, levels = names(p)))) / length(keys)
    expect_true(all(keys %in% names(p)), info = k)
    if (nzchar(Sys.getenv("RP_VERBOSE"))) {
      message(sprintf("case %d: TV %.4f, accepted %s", k, 0.5 * sum(abs(emp - p)),
                      paste(rec$merge_split$accepts, collapse = "/")))
    }
    expect_lt(0.5 * sum(abs(emp - p)), 0.035, label = paste("TV, case", k))
    # the three kinds of move are accepted, so the test is of them
    expect_true(all(rec$merge_split$accepts > 300), info = k)
    expect_equal(rec$entropy, uncertain_description_length(rec$state), tolerance = 1e-10)
  }
})

test_that("merge-split and SBM-informed proposals sample the exact joint posterior", {
  g3 <- function(dir = FALSE) graph_add_edges(graph_create(3L, directed = dir),
                                              rbind(c(1, 2), c(2, 3)))
  gb <- graph_add_edges(graph_create(4L, directed = FALSE), rbind(c(1, 3), c(2, 4), c(1, 4)))
  tb <- c(0, 0, 1, 1)
  cases <- list(
    flat_dc = list(st = .rp_ec(uncertain_block_state(g3(), q = c(0.7, 0.4), q_default = 0.2,
                                                     nested = FALSE)), Emax = 7L),
    nested_ndc = list(st = .rp_ec(uncertain_block_state(g3(), q = c(0.7, 0.4), q_default = 0.2,
                                                        nested = TRUE, degree_corrected = FALSE)),
                      Emax = 7L),
    measured_nested_dc = list(st = .rp_ec(measured_block_state(g3(), n = c(3, 2), x = c(2, 1),
                                                               nested = TRUE)), Emax = 7L),
    directed_loops = list(st = .rp_ec(uncertain_block_state(g3(TRUE), q = c(0.7, 0.4),
                                                            q_default = 0.15, nested = FALSE,
                                                            self_loops = TRUE), 0.7), Emax = 5L),
    bipartite_nested = list(st = .rp_ec(uncertain_block_state(gb, q = c(0.7, 0.4, 0.55),
                                                              q_default = 0.2, nested = TRUE,
                                                              type = tb), 1), Emax = 6L,
                            type = tb)
  )
  for (nm in names(cases)) {
    x <- cases[[nm]]
    st <- x$st
    ex <- .rp_exact(st, x$Emax, st$nested, x$type)
    expect_lt(ex$shell, 2e-3, label = paste("truncated mass,", nm))
    set.seed(11L)
    rec <- reconstruct_network(st, nsamples = 30000L, burnin = 300L, thin = 2L, pedges = 0.5,
                               d = 0.3, init_sbm = FALSE, collect_partitions = TRUE,
                               sbm_proposals = TRUE)
    cmp <- .rp_compare(ex, rec, st$directed)
    if (nzchar(Sys.getenv("RP_VERBOSE"))) {
      message(sprintf("%s: TV %.4f, edge %.4f, weight %.4f, shell %.1e", nm, cmp$tv, cmp$edge,
                      cmp$weight, ex$shell))
    }
    expect_lt(cmp$tv, 0.03, label = paste("partition TV,", nm))
    expect_lt(cmp$edge, 0.02, label = paste("edge probabilities,", nm))
    expect_lt(cmp$weight, 0.03, label = paste("mean multiplicities,", nm))
    expect_true(all(rec$merge_split$accepts > 300), info = nm)
    expect_true(all(rec$edge_proposals$accepts > 300), info = nm)
    expect_equal(rec$entropy, uncertain_description_length(rec$state), tolerance = 1e-10)
  }
})

test_that("multiplicity jumps pass a multiplicity that the measurement forbids", {
  # the second dyad may hold 0 or 2 edges but not 1: steps of one edge cannot
  # reach 2, and the sampler without heat-bath updates then missed that state
  g <- graph_add_edges(graph_create(3L, directed = FALSE), rbind(c(1, 2), c(2, 3)))
  dy <- rbind(c(1L, 2L), c(2L, 3L))
  m <- dyad_measurement("table", dy, table = list(c(-1, 0, -0.5, -2), c(0, -Inf, -0.2)),
                        default = c(0, -1, -3))
  st <- latent_poisson_block_state(g, m, nested = FALSE, latent_edges = dy[1L, , drop = FALSE])
  ex <- .rp_exact(st, 7L, FALSE)
  expect_lt(ex$shell, 1e-3)
  run <- function(sbm) {
    set.seed(3)
    rec <- reconstruct_network(st, nsamples = 40000L, burnin = 300L, thin = 2L, d = 0.3,
                               init_sbm = FALSE, collect_partitions = TRUE, heat_bath = 0,
                               sbm_proposals = sbm)
    .rp_compare(ex, rec, FALSE)
  }
  # the forbidden value is passed by jumps only, one step in five, so the
  # two-edge state is visited in long runs: its error is larger than that of
  # the other tests (sd 0.015 in the mean multiplicity at 30,000 samples)
  on <- run(TRUE)
  expect_lt(on$edge, 0.03)
  expect_lt(on$weight, 0.05)
  expect_lt(on$tv, 0.03)
  # without jumps the dyad never holds two edges: the error is its exact mean
  expect_gt(run(FALSE)$weight, 0.08)
})

test_that("the proposals can be turned off, and d = 0 keeps the number of groups", {
  g <- graph_add_edges(graph_create(6L, directed = FALSE), rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6), c(3, 4)))
  st <- uncertain_block_state(g, q = rep(0.8, 6L), q_default = 0.05, nested = FALSE)
  set.seed(1)
  off <- reconstruct_network(st, nsamples = 50L, burnin = 10L, init_sbm = FALSE,
                             merge_split = FALSE, sbm_proposals = FALSE)
  expect_equal(sum(off$merge_split$attempts), 0)
  expect_equal(sum(off$edge_proposals$attempts), 0)
  def <- reconstruct_network(st, nsamples = 50L, burnin = 10L, init_sbm = FALSE)
  expect_gt(sum(def$merge_split$attempts), 0)
  expect_equal(sum(def$edge_proposals$attempts), 0)   # informed proposals are off by default
  on <- reconstruct_network(st, nsamples = 50L, burnin = 10L, init_sbm = FALSE,
                            sbm_proposals = TRUE)
  expect_gt(sum(on$merge_split$attempts), 0)
  expect_gt(sum(on$edge_proposals$attempts), 0)
  fixed <- reconstruct_network(st, nsamples = 50L, burnin = 10L, init_sbm = FALSE, d = 0,
                               collect_partitions = TRUE)
  expect_equal(sum(fixed$merge_split$attempts), 0)
  expect_true(all(vapply(fixed$partitions, function(b) max(b[[1L]]), 0) == 1))
  expect_error(reconstruct_network(st, merge_split = NA), "merge_split")
  expect_error(reconstruct_network(st, sbm_proposals = "yes"), "sbm_proposals")
  expect_error(infer_triadic_closure(latent_closure_block_state(g, L = 1L), merge_split = 2),
               "merge_split")
})

test_that("greedy sweeps with the new proposals never lengthen the description", {
  set.seed(5)
  N <- 40L
  b <- rep(1:2, each = N / 2L)
  pr <- t(utils::combn(N, 2L))
  keep <- stats::runif(nrow(pr)) < ifelse(b[pr[, 1L]] == b[pr[, 2L]], 0.35, 0.03)
  g <- graph_add_edges(graph_create(N), pr[keep, ])
  st <- measured_block_state(g, n = rep(2, sum(keep)), x = rep(2, sum(keep)), nested = TRUE)
  S <- uncertain_description_length(st)
  for (i in 1:6) {
    rec <- reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = 5L, beta = Inf,
                               init_sbm = FALSE)
    S1 <- uncertain_description_length(rec$state)
    expect_equal(rec$entropy, S1, tolerance = 1e-9)
    expect_lte(S1, S + 1e-9)
    S <- S1
    st <- rec$state
  }
  # a merge or a split was taken on the way down
  expect_gt(max(st$bs[[1L]]), 1L)
})

test_that("merge-split moves sample the exact partition posterior of a closure state", {
  tri <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4))
  g <- graph_add_edges(graph_create(4L, directed = FALSE), tri)
  for (nested in c(FALSE, TRUE)) {
    st <- latent_closure_block_state(g, L = 1L, nested = nested, degree_corrected = TRUE)
    H <- .rp_hierarchies(4L, nested)
    S <- vapply(H, function(h) { s <- st; s$bs <- h; closure_description_length(s) }, 0)
    p <- exp(-(S - min(S)))
    p <- p / sum(p)
    names(p) <- vapply(H, .rp_hkey, "")
    set.seed(3L + nested)
    res <- infer_triadic_closure(st, nsamples = 20000L, burnin = 200L, pedges = 0, d = 0.3,
                                 init_sbm = FALSE, collect_partitions = TRUE)
    keys <- vapply(res$partitions, .rp_hkey, "")
    emp <- as.numeric(table(factor(keys, levels = names(p)))) / length(keys)
    expect_lt(0.5 * sum(abs(emp - p)), 0.035, label = paste("TV, nested", nested))
    expect_true(all(res$merge_split$accepts > 300))
    expect_equal(res$entropy, closure_description_length(res$state), tolerance = 1e-10)
  }
})
