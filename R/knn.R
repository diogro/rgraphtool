.knn_input <- function(x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) {
    stop("x must be a numeric matrix with one row per point", call. = FALSE)
  }
  if (nrow(x) < 2L) stop("x must have at least 2 rows", call. = FALSE)
  if (ncol(x) < 1L) stop("x must have at least 1 column", call. = FALSE)
  if (any(!is.finite(x))) stop("x must not contain NA, NaN or infinite values", call. = FALSE)
  storage.mode(x) <- "double"
  x
}

.knn_k <- function(k, n) {
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k != floor(k) ||
      k < 1 || k > n - 1) {
    stop(sprintf("k must be a whole number between 1 and nrow(x) - 1 = %d", n - 1L),
         call. = FALSE)
  }
  as.integer(k)
}

knn_neighbors <- function(x, k = 15L, metric = c("euclidean", "cosine"),
                          nthreads = NULL) {
  metric <- match.arg(metric)
  x <- .knn_input(x)
  k <- .knn_k(k, nrow(x))
  res <- cpp_knn(x, k, identical(metric, "cosine"), resolve_nthreads(nthreads))
  if (!is.null(rownames(x))) {
    rownames(res$index) <- rownames(x)
    rownames(res$distance) <- rownames(x)
  }
  res
}

knn_graph <- function(x, k = 15L, mode = c("union", "mutual"),
                      metric = c("euclidean", "cosine"), nthreads = NULL) {
  mode <- match.arg(mode)
  metric <- match.arg(metric)
  x <- .knn_input(x)
  n <- nrow(x)
  k <- .knn_k(k, n)
  nb <- cpp_knn(x, k, identical(metric, "cosine"), resolve_nthreads(nthreads))

  from <- rep.int(seq_len(n), k)
  to <- as.vector(nb$index)
  dist <- as.vector(nb$distance)
  lo <- pmin(from, to)
  hi <- pmax(from, to)
  key <- (lo - 1) * n + hi
  ord <- order(key)
  key <- key[ord]
  lo <- lo[ord]
  hi <- hi[ord]
  dist <- dist[ord]
  # A pair listed from both ends appears twice in a row.
  first <- !duplicated(key)
  keep <- if (mode == "union") {
    first
  } else {
    first & c(key[-1L] == key[-length(key)], FALSE)
  }

  g <- graph_create(n, directed = FALSE)
  if (!is.null(rownames(x))) {
    graph_set_vertex_property(g, "name", as.character(rownames(x)))
  }
  if (any(keep)) {
    graph_add_edges(g, cbind(lo[keep], hi[keep]),
                    properties = list(distance = dist[keep]))
  }
  g
}
