#' Sample a nested block-factor model
#'
#' Posterior sampling of a nested block-factor model: a Gaussian model of
#' the rows of `Z` in which items share latent block factors, and block
#' factors share factors at higher levels. Each item is `lambda` times its
#' block's factor plus noise, each factor is `a` times its parent's factor
#' plus noise, and roots are independent. Everything is on the correlation
#' scale, so item `i` and item `j` correlate by
#' `lambda_i * lambda_j * Theta[b_i, b_j]`, where `Theta` is itself a
#' block-factor model of the factors one level up. The model is
#' non-assortative: anti-correlated items or blocks share a factor through
#' loadings of opposite sign.
#'
#' Nothing is thresholded or fitted:
#' - loadings are uniform on a grid in (-1, 1), or in (0, 1) for items with
#'   `positive = TRUE`, and are sampled with the partition;
#' - partitions take the nonparametric partition prior at every level, so
#'   the number of blocks is sampled.
#'
#' An item in a singleton block shares no factor with any other item: on
#' pure noise every item stays a singleton. That answer, "no shared factor",
#' is distinct from one block, which means one general factor.
#'
#' The sampler is a partially collapsed Gibbs sweep with merge-split moves
#' at every level. Memory is O((N + B) df), and a sweep costs
#' O(N B df). No N x N or B x B matrix is formed.
#'
#' @param Z Numeric matrix, items x coordinates: residuals in an orthonormal
#'   basis of the residual space (for expression data, genes x residual df).
#'   Rows are rescaled to `||z||^2 = ncol(Z)`.
#' @param layers Optional vector with one value per column of `Z`, assigning
#'   the coordinates to layers (conditions). All layers share the blocks and
#'   the tree above them, and every loading is one per layer, so an item can
#'   follow its block's factor in one layer and not in another. Rows are
#'   then rescaled within each layer. Default: one layer.
#' @param init Optional initial partition of the rows (positive integer
#'   labels). Default: every item its own block.
#' @param levels Number of levels above the items (default 3).
#' @param grid Number of grid points for loadings (default 50).
#' @param positive If `TRUE`, item loadings are positive, so anti-correlated
#'   items fall in different blocks. Higher-level loadings keep a free sign.
#' @param sweeps,burnin,thin Sweeps kept after `burnin`; every `thin`-th is
#'   stored.
#' @param merge_split Merge-split proposals per sweep: one number for
#'   every level, or two, for the items and for each level above them
#'   (default `c(max(20, N / 5), 20)`).
#' @param chains Independent chains, each started from `init`.
#' @param cores Forked workers for the chains (see [parallel_starts()]).
#' @param verbose Print progress every 10 sweeps.
#' @return An object of class `block_factor_posterior`: `chains`, a list
#'   with, per chain, `samples` (each an integer matrix N x levels of
#'   ancestor codes: `id + 1e6 * (level - 1)`, the item's ancestor at that
#'   level, or the root it stops at below it), `trace`, and the final
#'   `blocks`, `loadings` and `levels`. With `layers`, `loadings` is a
#'   matrix with one column per layer, and the columns of `Z` are taken in
#'   layer order (`layer_names`). Use [block_factor_labels()] and
#'   [block_factor_robustness()] to read it.
#' @export
sample_block_factor <- function(Z, init = NULL, levels = 3L, grid = 50L, positive = FALSE,
                                sweeps = 200L, burnin = 100L, thin = 5L, merge_split = NULL,
                                chains = 1L, cores = NULL, verbose = FALSE, layers = NULL) {
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z))) {
    stop("Z must be a finite numeric matrix", call. = FALSE)
  }
  N <- nrow(Z); d <- ncol(Z)
  if (N < 2L || d < 2L) stop("Z needs at least 2 rows and 2 columns", call. = FALSE)
  if (is.null(layers)) {
    layer_names <- NULL
    layer_sizes <- d
    ss <- rowSums(Z^2)
    if (any(ss <= 0)) stop("rows of Z must not be all zero", call. = FALSE)
    Z <- Z / sqrt(ss / d)
  } else {
    if (length(layers) != d || anyNA(layers)) {
      stop("layers must give one layer for every column of Z", call. = FALSE)
    }
    lf <- factor(layers, levels = unique(layers))
    layer_names <- levels(lf)
    layer_sizes <- as.integer(table(lf))
    if (any(layer_sizes < 2L)) stop("every layer needs at least 2 columns of Z", call. = FALSE)
    ord <- order(as.integer(lf))
    Z <- Z[, ord, drop = FALSE]
    at <- rep(seq_along(layer_sizes), layer_sizes)
    for (q in seq_along(layer_sizes)) {
      cols <- which(at == q)
      ss <- rowSums(Z[, cols, drop = FALSE]^2)
      if (any(ss <= 0)) {
        stop(sprintf("rows of Z must not be all zero in layer '%s'", layer_names[q]), call. = FALSE)
      }
      Z[, cols] <- Z[, cols, drop = FALSE] / sqrt(ss / length(cols))
    }
  }
  if (is.null(init)) init <- seq_len(N)
  init <- validate_label_vector(init, "init")
  if (length(init) != N || anyNA(init)) stop("init must label every row of Z", call. = FALSE)
  init <- match(init, unique(init))
  levels <- as.integer(levels); grid <- as.integer(grid)
  if (levels < 1L) stop("levels must be >= 1", call. = FALSE)
  if (grid < 2L) stop("grid must be >= 2", call. = FALSE)
  if (is.null(merge_split)) merge_split <- c(max(20L, N %/% 5L), 20L)
  merge_split <- as.integer(merge_split)
  if (length(merge_split) == 1L) merge_split <- c(merge_split, merge_split)
  if (length(merge_split) != 2L || anyNA(merge_split) || any(merge_split < 0L)) {
    stop("merge_split must be one or two non-negative integers", call. = FALSE)
  }
  run <- function(i) {
    out <- cpp_block_factor_sample(Z, init, levels, grid, isTRUE(positive), as.integer(sweeps),
                                   as.integer(burnin), as.integer(thin), merge_split[1L], merge_split[2L],
                                   isTRUE(verbose), layer_sizes)
    if (is.null(layer_names)) {
      out$loadings <- as.numeric(out$loadings)
      out$levels <- lapply(out$levels, function(lv) { lv$a <- as.numeric(lv$a); lv })
    } else {
      colnames(out$loadings) <- layer_names
      out$levels <- lapply(out$levels, function(lv) { colnames(lv$a) <- layer_names; lv })
    }
    out$samples <- lapply(out$samples, function(s) {
      m <- s$id + 1000000L * (s$level - 1L)
      dimnames(m) <- list(rownames(Z), paste0("level", seq_len(levels)))
      m
    })
    out
  }
  res <- parallel_starts(chains, run, cores = cores)
  structure(list(chains = res, items = rownames(Z), levels = levels, df = d,
                 positive = isTRUE(positive), layer_names = layer_names,
                 layer_sizes = if (is.null(layer_names)) NULL else stats::setNames(layer_sizes, layer_names)),
            class = "block_factor_posterior")
}

#' Labels from a block-factor posterior
#'
#' @param x A `block_factor_posterior`.
#' @param level Level (1 = blocks of items).
#' @param chain Chain index.
#' @param sample Sample index within the chain (default: the last), or
#'   `"consensus"` for the chain's consensus partition: the maximum
#'   marginal labels after aligning its samples
#'   ([partition_mode_state()]).
#' @return Integer labels, one per item: `1..B`, in order of first
#'   appearance.
#' @export
block_factor_labels <- function(x, level = 1L, chain = 1L, sample = NULL) {
  stopifnot(inherits(x, "block_factor_posterior"))
  s <- x$chains[[chain]]$samples
  if (!length(s)) stop("the chain kept no samples", call. = FALSE)
  if (identical(sample, "consensus")) {
    labs <- lapply(s, function(m) match(m[, level], unique(m[, level])))
    v <- mode_consensus(partition_mode_state(labs, relabel = TRUE, nested = FALSE))
    return(stats::setNames(match(v, unique(v)), x$items))
  }
  if (is.null(sample)) sample <- length(s)
  v <- s[[sample]][, level]
  stats::setNames(match(v, unique(v)), x$items)
}

#' Module robustness between independent chains
#'
#' For each module (a group of at least `min_size` items at `level`) in each
#' chain's partition: the mean, over the other chains, of its best Jaccard
#' index with a module of that chain. A chain's partition is its consensus
#' over kept samples by default, which is steadier than its last sample. The quantity matches
#' `module_robustness` in multi-chain partition posteriors. It is measured
#' between chains because chains of this model rarely visit each other's
#' modes.
#'
#' @param x A `block_factor_posterior` with at least two chains.
#' @param level Level (1 = blocks of items).
#' @param min_size Smallest module reported.
#' @param sample `"consensus"` (default) or `"last"`: which partition
#'   represents a chain.
#' @return A data frame with `chain`, `module`, `size` and `robustness`.
#' @export
block_factor_robustness <- function(x, level = 1L, min_size = 5L,
                                    sample = c("consensus", "last")) {
  sample <- match.arg(sample)
  stopifnot(inherits(x, "block_factor_posterior"))
  nc <- length(x$chains)
  if (nc < 2L) stop("robustness needs at least two chains", call. = FALSE)
  parts <- lapply(seq_len(nc), function(k) {
    block_factor_labels(x, level, chain = k, sample = if (sample == "last") NULL else "consensus")
  })
  out <- list()
  for (r in seq_len(nc)) {
    p <- parts[[r]]
    sz <- tabulate(p)
    for (m in which(sz >= min_size)) {
      mem <- which(p == m)
      j <- vapply(parts[-r], function(q) {
        max(vapply(split(seq_along(q), q), function(o) {
          length(intersect(mem, o)) / length(union(mem, o))
        }, numeric(1)))
      }, numeric(1))
      out[[length(out) + 1L]] <- data.frame(chain = r, module = m, size = length(mem),
                                            robustness = mean(j))
    }
  }
  if (!length(out)) {
    return(data.frame(chain = integer(0), module = integer(0), size = integer(0),
                      robustness = numeric(0)))
  }
  do.call(rbind, out)
}

#' @export
print.block_factor_posterior <- function(x, ...) {
  nc <- length(x$chains)
  tr <- do.call(rbind, lapply(x$chains, function(ch) ch$trace))
  half <- tr[, "sweep"] > max(tr[, "sweep"]) / 2
  cat(sprintf("Nested block-factor posterior: %d items, df %d, %d levels, %d chain%s\n",
              length(x$items), x$df, x$levels, nc, if (nc == 1L) "" else "s"))
  for (h in seq_len(x$levels)) {
    b <- tr[half, paste0("B", h)]
    cat(sprintf("  level %d: %.1f groups (range %d-%d)\n", h, mean(b), min(b), max(b)))
  }
  cat(sprintf("  items sharing a factor: %.1f%%\n",
              100 * mean(tr[half, "genes_grouped"]) / length(x$items)))
  invisible(x)
}
