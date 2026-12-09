brute_knn <- function(x, k, metric = "euclidean") {
  if (metric == "cosine") {
    u <- x / sqrt(rowSums(x^2))
    d <- 1 - tcrossprod(u)
  } else {
    d <- as.matrix(stats::dist(x))
  }
  diag(d) <- Inf
  n <- nrow(x)
  idx <- t(vapply(seq_len(n), function(i) order(d[i, ], seq_len(n))[seq_len(k)],
                  integer(k)))
  dst <- t(vapply(seq_len(n), function(i) d[i, idx[i, ]], numeric(k)))
  list(index = idx, distance = unname(dst))
}

test_that("knn_neighbors matches brute force for both metrics", {
  set.seed(11)
  x <- matrix(rnorm(80 * 5), 80, 5)
  for (metric in c("euclidean", "cosine")) {
    ref <- brute_knn(x, 7, metric)
    got <- knn_neighbors(x, k = 7, metric = metric, nthreads = 1)
    expect_identical(unname(got$index), ref$index)
    expect_equal(unname(got$distance), ref$distance, tolerance = 1e-12)
  }
})

test_that("knn_neighbors breaks ties by index and ignores the thread count", {
  # Points on a grid have many equal distances.
  x <- as.matrix(expand.grid(1:6, 1:6))
  ref <- brute_knn(x, 4)
  one <- knn_neighbors(x, k = 4, nthreads = 1)
  many <- knn_neighbors(x, k = 4, nthreads = 4)
  expect_identical(unname(one$index), ref$index)
  expect_identical(one, many)
})

test_that("knn_graph builds the union and mutual graphs", {
  set.seed(12)
  x <- matrix(rnorm(60 * 3), 60, 3, dimnames = list(paste0("p", 1:60), NULL))
  k <- 5
  ref <- brute_knn(x, k)
  A <- matrix(FALSE, 60, 60)
  A[cbind(rep(1:60, k), as.vector(ref$index))] <- TRUE
  D <- as.matrix(stats::dist(x))

  for (mode in c("union", "mutual")) {
    S <- if (mode == "union") A | t(A) else A & t(A)
    want <- which(S & upper.tri(S), arr.ind = TRUE)
    want <- want[order(want[, 1], want[, 2]), , drop = FALSE]
    g <- knn_graph(x, k = k, mode = mode)
    e <- graph_edges(g)
    expect_false(g$directed)
    expect_equal(graph_num_vertices(g), 60)
    expect_equal(unname(as.matrix(e[, 1:2])), unname(want), ignore_attr = TRUE)
    expect_equal(graph_edge_property(g, "distance"), D[want], tolerance = 1e-12)
    expect_identical(graph_vertex_property(g, "name"), rownames(x))
  }
  expect_true(all(graph_degree(knn_graph(x, k = k)) >= k))
  expect_true(all(graph_degree(knn_graph(x, k = k, mode = "mutual")) <= k))
})

test_that("knn inputs are validated", {
  x <- matrix(rnorm(20), 10, 2)
  expect_error(knn_neighbors(x, k = 10), "between 1 and")
  expect_error(knn_neighbors(x, k = 0), "between 1 and")
  expect_error(knn_neighbors(x, k = 2.5), "between 1 and")
  x[3, 1] <- NA
  expect_error(knn_graph(x), "must not contain")
  expect_error(knn_graph(letters), "numeric matrix")
  z <- matrix(rnorm(20), 10, 2)
  z[4, ] <- 0
  expect_error(knn_neighbors(z, k = 3, metric = "cosine"), "nonzero length")
})
