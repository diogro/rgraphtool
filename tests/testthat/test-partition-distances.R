# Partition comparison measures and overlap centres, against graph-tool 4.2.
# The fixture is written by tools/reference/parity42/partition_distances.py.

read_pd_fixture <- function() {
  lines <- readLines(test_path("fixtures", "partition_distances_gt42.txt"))
  cases <- list()
  cur <- NULL
  ints <- function(f) as.integer(f)
  for (ln in lines) {
    f <- strsplit(ln, " ", fixed = TRUE)[[1L]]
    key <- f[1L]
    f <- f[-1L]
    if (key == "case") {
      cur <- f[1L]
      cases[[cur]] <- list(val = list(), b = list(), c = list(), edge = list())
    } else if (key %in% c("x", "y", "init")) {
      cases[[cur]][[key]] <- ints(f)
    } else if (key == "val") {
      cases[[cur]]$val[[f[1L]]] <- if (f[2L] == "error") NA_real_ else as.numeric(f[2L])
    } else {
      cases[[cur]][[key]][[length(cases[[cur]][[key]]) + 1L]] <- ints(f)
    }
  }
  cases
}

pd_cases <- read_pd_fixture()
pd_pairs <- pd_cases[vapply(pd_cases, function(z) !is.null(z$val$vi), NA)]

pd_measures <- function(x, y) {
  ami <- function(m) mutual_information(x, y, adjusted = TRUE, avg_method = m)
  list(
    vi = variation_information(x, y),
    vi_norm = variation_information(x, y, norm = TRUE),
    mi = mutual_information(x, y),
    mi_norm = mutual_information(x, y, norm = TRUE),
    ami_min = ami("min"), ami_max = ami("max"),
    ami_arithmetic = ami("arithmetic"), ami_geometric = ami("geometric"),
    rmi = reduced_mutual_information(x, y),
    rmi_asymmetric = reduced_mutual_information(x, y, norm = TRUE),
    rmi_symmetric = reduced_mutual_information(x, y, norm = TRUE,
                                               norm_method = "symmetric"),
    ri = rand_index(x, y),
    ari = rand_index(x, y, adjusted = TRUE),
    sj = split_join_distance(x, y)
  )
}

# The adjusted mutual information divides MI - E[MI] by avg(Hx, Hy) - E[MI].
# When one partition is a single group or all singletons, MI = E[MI], and with
# the "min" and "geometric" averages the denominator is zero as well: the
# value is then rounding noise divided by machine epsilon, in graph-tool as
# here. These values are not compared.
pd_ami <- c("ami_min", "ami_max", "ami_arithmetic", "ami_geometric")
pd_ill_conditioned <- list(one_group_vs_random = pd_ami,
                           random_vs_one_group = pd_ami,
                           singletons_vs_random = pd_ami)

test_that("the measures match graph-tool 4.2", {
  expect_gte(length(pd_pairs), 25L)
  n_compared <- 0L
  worst <- 0
  for (name in names(pd_pairs)) {
    z <- pd_pairs[[name]]
    got <- pd_measures(z$x, z$y)
    for (m in setdiff(names(z$val), pd_ill_conditioned[[name]])) {
      ref <- z$val[[m]]
      if (is.na(ref)) {
        # NaN in graph-tool, or a ZeroDivisionError (NA in the fixture)
        expect_true(is.nan(got[[m]]), info = paste(name, m))
      } else {
        err <- abs(got[[m]] - ref) / max(1, abs(ref))
        expect_lt(err, 1e-10, label = paste(name, m))
        worst <- max(worst, err)
      }
      n_compared <- n_compared + 1L
    }
  }
  expect_gte(n_compared, 330L)
  expect_lt(worst, 1e-10)
})

test_that("ill-conditioned adjusted values stay finite", {
  for (name in names(pd_ill_conditioned)) {
    z <- pd_pairs[[name]]
    got <- pd_measures(z$x, z$y)
    expect_true(all(is.finite(unlist(got[pd_ill_conditioned[[name]]]))), info = name)
  }
})

test_that("degenerate partitions follow graph-tool", {
  one <- rep(7L, 20L)
  single <- seq_len(20L)
  # identical partitions
  for (p in list(one, single, rep(1:4, 5L))) {
    expect_equal(variation_information(p, p), 0)
    expect_equal(rand_index(p, p), 1)
    expect_equal(rand_index(p, p, adjusted = TRUE), 1)
    expect_equal(split_join_distance(p, p), 0)
    expect_equal(split_join_distance(p, p, norm = TRUE), 0)
  }
  # a single group has no entropy: the normalised MI and RMI are undefined
  expect_equal(mutual_information(one, one), 0)
  expect_true(is.nan(mutual_information(one, one, norm = TRUE)))
  expect_equal(mutual_information(one, one, adjusted = TRUE), 0)
  expect_equal(reduced_mutual_information(one, one), 0)
  expect_true(is.nan(reduced_mutual_information(one, one, norm = TRUE)))
  expect_true(is.nan(reduced_mutual_information(one, single, norm = TRUE)))
  expect_true(is.nan(reduced_mutual_information(one, one, norm = TRUE,
                                                norm_method = "symmetric")))
  # one group against singletons: as far apart as two partitions can be
  expect_equal(variation_information(one, single), log(20))
  expect_equal(variation_information(one, single, norm = TRUE), 1)
  expect_equal(mutual_information(one, single, norm = TRUE), 0)
  expect_equal(rand_index(one, single), 0)
  expect_equal(rand_index(one, single, adjusted = TRUE), 0)
  expect_equal(split_join_distance(one, single), 19)
  expect_equal(mutual_information(single, single), log(20))
  expect_equal(mutual_information(single, single, norm = TRUE), 1)
  expect_equal(mutual_information(single, single, adjusted = TRUE), 1)
  # one item
  expect_equal(variation_information(1, 5), 0)
  expect_true(is.nan(variation_information(1, 5, norm = TRUE)))
  expect_equal(rand_index(1, 5), 1)
  expect_equal(rand_index(1, 5, adjusted = TRUE), 1)
  # no items
  e <- integer(0)
  expect_true(is.nan(variation_information(e, e)))
  expect_true(is.nan(mutual_information(e, e)))
  expect_true(is.nan(mutual_information(e, e, adjusted = TRUE)))
  expect_true(is.nan(reduced_mutual_information(e, e)))
  expect_equal(rand_index(e, e), 1)
  expect_equal(rand_index(e, e, adjusted = TRUE), 1)
  expect_equal(split_join_distance(e, e), 0)
  expect_equal(split_join_distance(e, e, norm = TRUE), 0)
})

test_that("labels are arbitrary and inputs are validated", {
  set.seed(1)
  x <- sample(5L, 200L, replace = TRUE)
  y <- sample(4L, 200L, replace = TRUE)
  ref <- pd_measures(x, y)
  # relabelled, with gaps, negative labels, doubles, strings and factors
  perm <- c(-3L, 900L, 0L, 17L, 5L)
  expect_equal(pd_measures(perm[x], y), ref, tolerance = 1e-12)
  expect_equal(pd_measures(as.numeric(perm[x]), y * 1e6), ref, tolerance = 1e-12)
  expect_equal(pd_measures(letters[x], factor(LETTERS[y], levels = LETTERS)), ref,
               tolerance = 1e-12)
  # symmetric measures
  sym <- setdiff(names(ref), "rmi_asymmetric")
  expect_equal(pd_measures(y, x)[sym], ref[sym], tolerance = 1e-12)

  fns <- list(variation_information, mutual_information, reduced_mutual_information,
              rand_index, split_join_distance, contingency_graph)
  for (f in fns) {
    expect_error(f(c(1L, NA), c(1L, 2L)), "missing")
    expect_error(f(c(1L, 2L), c("a", NA)), "missing")
    expect_error(f(1:3, 1:2), "same length")
    expect_error(f(c(1, 2.5), c(1, 2)), "integer group labels")
    expect_error(f(list(1, 2), c(1, 2)), "vector of group labels")
  }
  expect_error(variation_information(x, y, norm = NA), "TRUE or FALSE")
  expect_error(mutual_information(x, y, avg_method = "harmonic"))
  expect_error(reduced_mutual_information(x, y, norm_method = "other"))
  expect_error(rand_index(x, y, adjusted = "yes"), "TRUE or FALSE")
})

test_that("the measures satisfy their identities", {
  set.seed(2)
  x <- sample(12L, 500L, replace = TRUE)
  y <- sample(7L, 500L, replace = TRUE)
  h <- function(p) { n <- tabulate(p); n <- n[n > 0] / length(p); -sum(n * log(n)) }
  mi <- mutual_information(x, y)
  expect_equal(variation_information(x, y), h(x) + h(y) - 2 * mi, tolerance = 1e-12)
  expect_equal(mutual_information(x, y, norm = TRUE), 2 * mi / (h(x) + h(y)),
               tolerance = 1e-12)
  expect_equal(variation_information(x, y, norm = TRUE),
               variation_information(x, y) / log(500), tolerance = 1e-12)
  expect_equal(split_join_distance(x, y, norm = TRUE),
               split_join_distance(x, y) / 1000, tolerance = 1e-12)
  tab <- table(x, y)
  expect_equal(split_join_distance(x, y),
               2 * 500 - sum(apply(tab, 1, max)) - sum(apply(tab, 2, max)))
  # norm is ignored when adjusted, as in graph-tool
  expect_equal(mutual_information(x, y, norm = TRUE, adjusted = TRUE),
               mutual_information(x, y, adjusted = TRUE))
  # expected mutual information, from the hypergeometric definition
  emi <- 0
  for (a in rowSums(tab)) for (b in colSums(tab)) {
    m <- max(1, a + b - 500):min(a, b)
    emi <- emi + sum(m / 500 * log(500 * m / (a * b)) * dhyper(m, a, 500 - a, b))
  }
  expect_equal(mutual_information(x, y, adjusted = TRUE),
               (mi - emi) / ((h(x) + h(y)) / 2 - emi), tolerance = 1e-10)
})

test_that("the Rand indices agree with pair counting", {
  pair_counts <- function(x, y) {
    same_x <- outer(x, x, "==")
    same_y <- outer(y, y, "==")
    up <- upper.tri(same_x)
    c(a = sum(same_x[up] & same_y[up]), b = sum(same_x[up] & !same_y[up]),
      c = sum(!same_x[up] & same_y[up]), d = sum(!same_x[up] & !same_y[up]))
  }
  set.seed(3)
  for (i in 1:6) {
    n <- c(10L, 40L, 120L, 120L, 300L, 300L)[i]
    x <- sample(c(2L, 3L, 6L, 15L, 4L, 40L)[i], n, replace = TRUE)
    y <- if (i %% 2L) sample(5L, n, replace = TRUE) else {
      k <- sample(n, n %/% 4L); z <- x; z[k] <- sample(x[k]); z
    }
    p <- pair_counts(x, y)
    tot <- sum(p)
    expect_equal(rand_index(x, y), unname((p["a"] + p["d"]) / tot), tolerance = 1e-12)
    # Hubert and Arabie (1985): (a - E) / (max - E), E the expected number of
    # pairs together in both partitions
    e <- (p["a"] + p["b"]) * (p["a"] + p["c"]) / tot
    mx <- ((p["a"] + p["b"]) + (p["a"] + p["c"])) / 2
    expect_equal(rand_index(x, y, adjusted = TRUE), unname((p["a"] - e) / (mx - e)),
                 tolerance = 1e-12)
  }
})

test_that("the adjusted Rand index agrees with mclust and igraph", {
  set.seed(4)
  x <- sample(9L, 400L, replace = TRUE)
  y <- x
  y[1:150] <- sample(9L, 150L, replace = TRUE)
  ari <- rand_index(x, y, adjusted = TRUE)
  if (requireNamespace("mclust", quietly = TRUE)) {
    expect_equal(ari, mclust::adjustedRandIndex(x, y), tolerance = 1e-12)
  }
  if (requireNamespace("igraph", quietly = TRUE)) {
    expect_equal(ari, igraph::compare(x, y, method = "adjusted.rand"), tolerance = 1e-12)
    expect_equal(rand_index(x, y), igraph::compare(x, y, method = "rand"),
                 tolerance = 1e-12)
    expect_equal(variation_information(x, y), igraph::compare(x, y, method = "vi"),
                 tolerance = 1e-12)
    expect_equal(split_join_distance(x, y),
                 igraph::compare(x, y, method = "split.join"))
  }
  skip_if_not_installed("mclust")
  skip_if_not_installed("igraph")
})

test_that("large sparse contingency tables are counted without a dense table", {
  set.seed(5)
  n <- 2e5L
  x <- sample(60000L, n, replace = TRUE)       # 60000 x 60000 cells if dense
  y <- sample(60000L, n, replace = TRUE)
  ex <- -sum(vapply(list(x, y), function(p) {
    c <- tabulate(p); c <- c[c > 0] / n; sum(c * log(c))
  }, 0))
  cell <- tabulate(match(paste(x, y), unique(paste(x, y)))) / n
  expect_equal(variation_information(x, y), -2 * sum(cell * log(cell)) - ex,
               tolerance = 1e-10)
  expect_equal(split_join_distance(x, x), 0)
  expect_equal(rand_index(x, x, adjusted = TRUE), 1)
})

test_that("contingency_graph() matches graph-tool", {
  z <- pd_cases$contingency
  g <- contingency_graph(z$x, z$y)
  lab <- graph_vertex_property(g, "label")
  part <- graph_vertex_property(g, "partition")
  expect_false(g$directed)
  expect_setequal(lab[!part], unique(z$x))
  expect_setequal(lab[part], unique(z$y))
  expect_equal(lab[!part], unique(z$x))        # in order of first appearance
  e <- graph_edges(g)
  expect_true(all(!part[e[, 1L]] & part[e[, 2L]]))
  got <- data.frame(x = lab[e[, 1L]], y = lab[e[, 2L]],
                    m = graph_edge_property(g, "mrs"))
  ref <- as.data.frame(do.call(rbind, z$edge))
  names(ref) <- c("x", "y", "m")
  ord <- function(d) d[order(d$x, d$y), ]
  expect_equal(unname(as.matrix(ord(got))), unname(as.matrix(ord(ref))))
  expect_equal(sum(got$m), length(z$x))
  # the table agrees with table()
  tab <- table(z$x, z$y)
  expect_equal(got$m, as.vector(tab[cbind(as.character(got$x), as.character(got$y))]))
  # string labels, and no items
  g2 <- contingency_graph(c("a", "b", "a"), c("u", "u", "v"))
  expect_equal(graph_vertex_property(g2, "label"), c("a", "b", "u", "v"))
  expect_equal(sort(graph_edge_property(g2, "mrs")), c(1, 1, 1))
  g0 <- contingency_graph(integer(0), integer(0))
  expect_equal(graph_num_vertices(g0), 0)
  expect_equal(graph_num_edges(g0), 0)
})

same_partition <- function(a, b) {
  identical(is.na(a), is.na(b)) &&
    isTRUE(all.equal(rand_index(a[!is.na(a)], b[!is.na(b)]), 1))
}

test_that("partition_overlap_center() matches graph-tool", {
  for (name in c("center_small", "center_planted", "center_planted_init",
                 "center_single")) {
    z <- pd_cases[[name]]
    bs <- lapply(z$b, function(b) b + 1L)
    init <- if (is.null(z$init)) NULL else z$init + 1L
    res <- partition_overlap_center(bs, init = init, return_partitions = TRUE)
    expect_equal(res$uncertainty, z$val$r, tolerance = 1e-10, info = name)
    expect_true(same_partition(res$center, z$c[[1L]]), info = name)
    # the returned partitions are relabelled copies, and the uncertainty is
    # their mean disagreement with the centre
    expect_length(res$partitions, length(bs))
    expect_true(all(mapply(same_partition, res$partitions, bs)), info = name)
    agree <- mean(vapply(res$partitions, function(b) mean(b == res$center), 0))
    expect_equal(res$uncertainty, 1 - agree, tolerance = 1e-12, info = name)
    # the centre is a fixed point
    again <- partition_overlap_center(bs, init = res$center)
    expect_equal(again$center, res$center, info = name)
  }
})

test_that("partition_overlap_center() handles absent items and bad input", {
  bs <- list(c(1L, 1L, 2L, 2L, NA), c(2L, 2L, 1L, 1L, NA), c(1L, 1L, 2L, NA, NA))
  res <- partition_overlap_center(bs)
  expect_true(is.na(res$center[5L]))
  expect_true(same_partition(res$center[1:4], c(1L, 1L, 2L, 2L)))
  expect_equal(res$uncertainty, 0)
  expect_null(res$partitions)
  expect_error(partition_overlap_center(list()), "non-empty list")
  expect_error(partition_overlap_center(list(1:3, 1:2)), "same length")
  expect_error(partition_overlap_center(list(1:3), init = 1:2), "length of the partitions")
  expect_error(partition_overlap_center(list(c(0L, 1L))), "positive integer")
})

test_that("nested_partition_overlap_center() matches graph-tool", {
  project <- function(levels) {            # group of every item at every level
    out <- list(levels[[1L]])
    for (l in seq_along(levels)[-1L]) out[[l]] <- levels[[l]][out[[l - 1L]]]
    out
  }
  for (name in c("nested_center_small", "nested_center_planted")) {
    z <- pd_cases[[name]]
    idx <- vapply(z$b, function(v) v[1L], 0L)
    bs <- lapply(split(z$b, idx), function(lv) lapply(lv, function(v) v[-(1:2)] + 1L))
    ref <- lapply(z$c, function(v) v[-1L] + 1L)
    ref <- lapply(ref, function(v) { v[v == 0L] <- NA; v })
    res <- nested_partition_overlap_center(unname(bs), return_partitions = TRUE)
    expect_equal(res$uncertainty, z$val$r, tolerance = 1e-10, info = name)
    expect_length(res$center, length(ref))
    got <- project(res$center)
    want <- project(ref)
    for (l in seq_along(ref)) {
      expect_true(same_partition(got[[l]], want[[l]]), info = paste(name, l))
    }
    expect_length(res$partitions, length(bs))
    expect_null(nested_partition_overlap_center(unname(bs))$partitions)
  }
  expect_error(nested_partition_overlap_center(list()), "non-empty list")
})
