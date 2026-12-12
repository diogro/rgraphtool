# Measures of the similarity of two partitions of the same items, and the
# maximum-overlap centre of a set of partitions. R counterparts of graph-tool
# 4.2's variation_information(), mutual_information(),
# reduced_mutual_information(), rand_index(), split_join_distance(),
# contingency_graph(), partition_overlap_center() and
# nested_partition_overlap_center().
#
# The pairwise measures are computed from the nonzero cells of the
# contingency table only: no groups x groups matrix is ever allocated.

# Group labels of the items, as integers 1..B in order of first appearance.
# Labels are arbitrary (integers with gaps, negative values, strings, factor
# levels), and a missing label is an error.
.pd_group_ids <- function(x, name) {
  if (is.factor(x)) {
    lev <- levels(x)
    x <- as.integer(x)
  } else {
    lev <- NULL
    if (is.null(x)) x <- integer(0)
    if (!(is.numeric(x) || is.character(x)) || !is.null(dim(x))) {
      stop(name, " must be a vector of group labels (integer, character or factor)",
           call. = FALSE)
    }
  }
  if (anyNA(x)) {
    stop(name, " must not contain missing labels", call. = FALSE)
  }
  if (is.double(x) && any(!is.finite(x) | x != floor(x))) {
    stop(name, " must contain integer group labels", call. = FALSE)
  }
  labels <- unique(x)
  id <- match(x, labels)
  if (!is.null(lev)) labels <- lev[labels]
  list(id = id, labels = labels)
}

# Nonzero cells of the contingency table of x and y, in order of first
# appearance: counts m, with the row (ix) and column (iy) of each, and the
# group sizes nx and ny.
.pd_contingency <- function(x, y) {
  gx <- .pd_group_ids(x, "x")
  gy <- .pd_group_ids(y, "y")
  n <- length(gx$id)
  if (length(gy$id) != n) {
    stop("x and y must have the same length", call. = FALSE)
  }
  bx <- length(gx$labels)
  by <- length(gy$labels)
  # integer keys while they fit, as they are faster to hash; doubles are exact
  # here (bx * by <= N^2 < 2^53)
  key <- if (as.double(bx) * by <= .Machine$integer.max) {
    (gx$id - 1L) * by + gy$id
  } else {
    (gx$id - 1) * by + gy$id
  }
  cells <- unique(key)
  m <- tabulate(match(key, cells), length(cells))
  ix <- as.integer((cells - 1) %/% by) + 1L
  iy <- as.integer(cells - (ix - 1) * by)
  list(N = n, m = as.double(m), ix = ix, iy = iy,
       nx = as.double(tabulate(gx$id, bx)), ny = as.double(tabulate(gy$id, by)),
       x_labels = gx$labels, y_labels = gy$labels)
}

.pd_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE", call. = FALSE)
  }
  x
}

.pd_xlogx <- function(n) sum(n * log(n))

#' @noRd
#' @export
variation_information <- function(x, y, norm = FALSE) {
  norm <- .pd_flag(norm, "norm")
  ct <- .pd_contingency(x, y)
  N <- ct$N
  vi <- (.pd_xlogx(ct$nx) + .pd_xlogx(ct$ny) - 2 * .pd_xlogx(ct$m)) / N
  if (norm) vi <- vi / log(N)
  vi
}

# Expected mutual information of two partitions with group sizes nx and ny
# when the items are permuted at random (Vinh, Epps and Bailey 2009). The
# term of a pair of groups depends only on their sizes, so it is computed
# once per pair of distinct sizes.
.pd_expected_mi <- function(nx, ny, N) {
  if (N == 0) return(0)
  ua <- sort(unique(nx))
  ca <- tabulate(match(nx, ua), length(ua))
  ub <- sort(unique(ny))
  cb <- tabulate(match(ny, ub), length(ub))
  lg <- lgamma(seq.int(0, N) + 1)      # lg[k + 1] = ln k!
  logN <- log(N)
  emi <- 0
  for (k in seq_along(ua)) {
    a <- ua[k]
    lo <- pmax(1, a + ub - N)
    len <- pmin(a, ub) - lo + 1
    m <- sequence(len, from = lo)
    b <- rep.int(ub, len)
    term <- m * (log(m) + logN - log(a) - log(b)) / N
    lp <- lg[a + 1] + lg[b + 1] + lg[N - a + 1] + lg[N - b + 1] - lg[N + 1] -
      lg[m + 1] - lg[a - m + 1] - lg[b - m + 1] - lg[N - a - b + m + 1]
    emi <- emi + ca[k] * sum(rep.int(cb, len) * term * exp(lp))
  }
  emi
}

#' @noRd
#' @export
mutual_information <- function(x, y, norm = FALSE, adjusted = FALSE,
                               avg_method = c("arithmetic", "min", "max",
                                              "geometric")) {
  norm <- .pd_flag(norm, "norm")
  adjusted <- .pd_flag(adjusted, "adjusted")
  avg_method <- match.arg(avg_method)
  ct <- .pd_contingency(x, y)
  N <- ct$N
  sx <- .pd_xlogx(ct$nx)
  sy <- .pd_xlogx(ct$ny)
  mi <- (.pd_xlogx(ct$m) - sx - sy) / N + log(N)
  if (!adjusted && !norm) return(mi)
  hx <- -sx / N + log(N)
  hy <- -sy / N + log(N)
  if (!adjusted) return(mi / ((hx + hy) / 2))
  emi <- .pd_expected_mi(ct$nx, ct$ny, N)
  avg <- switch(avg_method,
                arithmetic = (hx + hy) / 2,
                min = min(hx, hy),
                max = max(hx, hy),
                geometric = sqrt(hx * hy))
  r <- avg - emi
  if (is.nan(r)) return(NaN)
  # as graph-tool (and scikit-learn): keep the denominator away from zero
  eps <- .Machine$double.eps
  r <- if (r < 0) min(r, -eps) else max(r, eps)
  (mi - emi) / r
}

# Approximate logarithm of the number of contingency tables with row sums nx
# and column sums ny (all positive), as in Newman, Cantwell and Young (2020).
.pd_log_omega <- function(nx, ny) {
  N <- sum(nx)
  if (N == 0) return(0)
  bx <- length(nx)
  by <- length(ny)
  w <- N / (N + bx * by / 2)
  xr <- (1 - w) / bx + w * nx / N
  ys <- (1 - w) / by + w * ny / N
  mu <- (bx + 1) / (bx * sum(ys^2)) - 1 / bx
  nu <- (by + 1) / (by * sum(xr^2)) - 1 / by
  (bx - 1) * (by - 1) * log(N + bx * by / 2) +
    (bx + nu - 2) * sum(log(ys)) / 2 +
    (by + mu - 2) * sum(log(xr)) / 2 +
    lgamma(mu * bx) / 2 + lgamma(nu * by) / 2 -
    (by * (lgamma(nu) + lgamma(bx)) / 2 + bx * (lgamma(mu) + lgamma(by)) / 2)
}

.pd_rmi <- function(N, m, nx, ny) {
  (lgamma(N + 1) + sum(lgamma(m + 1)) - sum(lgamma(nx + 1)) -
     sum(lgamma(ny + 1)) - .pd_log_omega(nx, ny)) / N
}

#' @noRd
#' @export
reduced_mutual_information <- function(x, y, norm = FALSE,
                                       norm_method = c("asymmetric", "symmetric")) {
  norm <- .pd_flag(norm, "norm")
  norm_method <- match.arg(norm_method)
  ct <- .pd_contingency(x, y)
  rmi <- .pd_rmi(ct$N, ct$m, ct$nx, ct$ny)
  if (!norm) return(rmi)
  # RMI(x, x): the contingency table of x with itself is diagonal
  rxx <- .pd_rmi(ct$N, ct$nx, ct$nx, ct$nx)
  denom <- if (norm_method == "asymmetric") {
    rxx
  } else {
    (rxx + .pd_rmi(ct$N, ct$ny, ct$ny, ct$ny)) / 2
  }
  # undefined when the self-information is zero (a single group, or one item)
  if (is.nan(denom) || denom == 0) return(NaN)
  rmi / denom
}

#' @noRd
#' @export
rand_index <- function(x, y, adjusted = FALSE) {
  adjusted <- .pd_flag(adjusted, "adjusted")
  ct <- .pd_contingency(x, y)
  c2 <- function(a) a * (a - 1) / 2
  sij <- sum(c2(ct$m))
  si <- sum(c2(ct$nx))
  sj <- sum(c2(ct$ny))
  total <- c2(ct$N)
  if (total == 0) return(1)
  if (!adjusted) return(1 - (si + sj - 2 * sij) / total)
  e <- si * sj / total
  mx <- (si + sj) / 2
  if (mx == e) return(1)
  (sij - e) / (mx - e)
}

#' @noRd
#' @export
split_join_distance <- function(x, y, norm = FALSE) {
  norm <- .pd_flag(norm, "norm")
  ct <- .pd_contingency(x, y)
  # largest cell of every row and column of the contingency table
  o <- order(ct$m, decreasing = TRUE, method = "radix")
  mx <- ct$m[o][!duplicated(ct$ix[o])]
  my <- ct$m[o][!duplicated(ct$iy[o])]
  d <- 2 * ct$N - sum(mx) - sum(my)
  if (!norm) return(d)
  if (ct$N == 0) 0 else d / (2 * ct$N)
}

#' @noRd
#' @export
contingency_graph <- function(x, y) {
  ct <- .pd_contingency(x, y)
  bx <- length(ct$x_labels)
  by <- length(ct$y_labels)
  g <- graph_create(bx + by, directed = FALSE)
  graph_set_vertex_property(g, "label", c(ct$x_labels, ct$y_labels))
  graph_set_vertex_property(g, "partition", rep(c(FALSE, TRUE), c(bx, by)))
  graph_add_edges(g, cbind(ct$ix, bx + ct$iy), properties = list(mrs = ct$m))
  g
}

# Most common label of every column of the partitions x items matrix `mat`
# (NA: no label), with the fraction of the labelled rows that carry it. Ties
# go to the label that appears first, as in graph-tool.
.pd_column_modes <- function(mat) {
  n_items <- ncol(mat)
  ok <- !is.na(mat)
  item <- rep(seq_len(n_items), each = nrow(mat))[ok]
  lab <- mat[ok]
  label <- rep(NA_integer_, n_items)
  frac <- numeric(n_items)
  if (!length(lab)) return(list(label = label, frac = frac))
  top <- max(lab)
  key <- (item - 1) * top + lab
  cells <- unique(key)
  cnt <- tabulate(match(key, cells), length(cells))
  ci <- (cells - 1) %/% top + 1
  cl <- as.integer(cells - (ci - 1) * top)
  o <- order(ci, -cnt, method = "radix")       # stable: first appearance wins ties
  first <- o[!duplicated(ci[o])]
  label[ci[first]] <- cl[first]
  frac[ci[first]] <- cnt[first] / tabulate(item, n_items)[ci[first]]
  list(label = label, frac = frac)
}

.pd_n_changed <- function(old, new) {
  sum(is.na(old) != is.na(new)) + sum(old != new, na.rm = TRUE)
}

.pd_center_max_iter <- 10000L

#' @noRd
#' @export
partition_overlap_center <- function(partitions, init = NULL,
                                     return_partitions = FALSE) {
  return_partitions <- .pd_flag(return_partitions, "return_partitions")
  if (!is.list(partitions) || length(partitions) < 1L) {
    stop("partitions must be a non-empty list of partitions", call. = FALSE)
  }
  bs <- normalize_partition_list(partitions, nested = FALSE)
  n <- length(bs[[1L]])
  if (is.null(init)) {
    center <- rep(1L, n)
  } else {
    center <- validate_label_vector(init, "init")
    if (length(center) != n) {
      stop("init must have the length of the partitions", call. = FALSE)
    }
  }
  for (iter in seq_len(.pd_center_max_iter)) {
    bs <- lapply(bs, cpp_align_partition_labels, y = center)
    modes <- .pd_column_modes(do.call(rbind, bs))
    delta <- .pd_n_changed(center, modes$label)
    center <- modes$label
    if (delta == 0L) break
  }
  if (delta > 0L) {
    warning("partition_overlap_center() did not converge", call. = FALSE)
  }
  labelled <- !is.na(center)
  out <- list(center = center,
              uncertainty = if (any(labelled)) 1 - mean(modes$frac[labelled]) else 0)
  if (return_partitions) out$partitions <- bs
  out
}

#' @noRd
#' @export
nested_partition_overlap_center <- function(partitions, init = NULL,
                                            return_partitions = FALSE) {
  return_partitions <- .pd_flag(return_partitions, "return_partitions")
  if (!is.list(partitions) || length(partitions) < 1L) {
    stop("partitions must be a non-empty list of nested partitions", call. = FALSE)
  }
  bs <- normalize_partition_list(partitions, nested = TRUE)
  center <- if (is.null(init)) {
    lapply(bs[[1L]], function(b) rep(1L, length(b)))
  } else {
    validate_nested_label_list(init, "init")
  }
  pad <- function(v, n) c(v, rep(NA_integer_, max(0L, n - length(v))))[seq_len(n)]
  for (iter in seq_len(.pd_center_max_iter)) {
    # the centre covers every item (or group) of every partition
    for (l in seq_along(center)) {
      len <- vapply(bs, function(b) if (l <= length(b)) length(b[[l]]) else 0L, 0L)
      center[[l]] <- pad(center[[l]], max(len, length(center[[l]])))
    }
    bs <- lapply(bs, cpp_align_nested_partition_labels, y = center)
    delta <- 0L
    p <- 0
    w <- 0
    for (l in seq_along(center)) {
      nl <- length(center[[l]])
      rows <- lapply(bs, function(b) {
        if (l <= length(b)) pad(b[[l]], nl) else rep(NA_integer_, nl)
      })
      modes <- .pd_column_modes(do.call(rbind, rows))
      delta <- delta + .pd_n_changed(center[[l]], modes$label)
      center[[l]] <- modes$label
      labelled <- !is.na(modes$label)
      if (any(labelled)) {
        p <- p + (sum(labelled) - 1) * mean(modes$frac[labelled])
        w <- w + sum(labelled) - 1
      }
    }
    if (delta == 0L) break
  }
  if (delta > 0L) {
    warning("nested_partition_overlap_center() did not converge", call. = FALSE)
  }
  center <- lapply(center, function(v) {
    last <- which(!is.na(v))
    v[seq_len(if (length(last)) max(last) else 0L)]
  })
  out <- list(center = center, uncertainty = if (w > 0) 1 - p / w else 0)
  if (return_partitions) out$partitions <- bs
  out
}
