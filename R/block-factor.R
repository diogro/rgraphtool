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
#' The sampler is a partially collapsed Gibbs sweep with merge, split and
#' reshuffle moves at every level. Those moves act on a pair of items, the
#' second drawn half of the time among the items most correlated with the
#' first; a split part may join any group of the level above, a merge may
#' cross parents, and a reshuffle reallocates the items of two groups. Memory is O((N + B) df), and a sweep costs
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
#' @param spike With `layers`: whether an item's loading in a layer can be
#'   exactly zero. Loadings that are not zero are uniform on the grid.
#'   - `0` (default): never.
#'   - `"count"`: for each block and layer, the number of items with a
#'     non-zero loading is uniform on `0..n`, and which items those are is
#'     uniform given the number. A block in which all or none of the items
#'     are active in a layer is cheap, and one in which half are is
#'     expensive. An item can be zero in every layer; it is then independent
#'     of its block.
#'   - a number in (0, 1): every loading is zero with that fixed prior
#'     probability, though not in every layer. With this form, two unrelated
#'     blocks that are each active in a different layer cost nothing to
#'     merge, and they do merge.
#'
#'   Loadings of blocks on higher-level factors are always uniform. Ignored
#'   with one layer.
#' @param init Optional initial partition of the rows (positive integer
#'   labels). Default: every item its own block.
#' @param levels Number of levels above the items (default 3).
#' @param grid Number of grid points for loadings (default 50).
#' @param positive If `TRUE`, item loadings are positive, so anti-correlated
#'   items fall in different blocks. Higher-level loadings keep a free sign.
#' @param sweeps,burnin,thin Sweeps kept after `burnin`; every `thin`-th is
#'   stored.
#' @param merge_split Merge, split and reshuffle proposals per sweep: one
#'   number for every level, or two, for the items and for each level above
#'   them (default `c(max(20, N / 5), 20)`).
#' @param chains Independent chains, each started from `init`.
#' @param cores Forked workers for the chains (see [parallel_starts()]).
#' @param verbose Print progress every 10 sweeps.
#' @return An object of class `block_factor_posterior`: `chains`, a list
#'   with, per chain, `samples` (each an integer matrix N x levels of
#'   ancestor codes: `id + 1e6 * (level - 1)`, the item's ancestor at that
#'   level, or the root it stops at below it), `trace`, `log_prob` (per
#'   sweep, the log likelihood with every factor integrated out and the log
#'   prior; their sum is the log posterior up to a constant), and the final
#'   `blocks`, `loadings` and `levels`; `sample_loadings` holds the item
#'   loadings of every kept sweep (items x layers), which
#'   [block_factor_loadings()] summarizes. With `layers`, `loadings` is a
#'   matrix with one column per layer, and the columns of `Z` are taken in
#'   layer order (`layer_names`). Use [block_factor_labels()] and
#'   [block_factor_robustness()] to read it.
#' @export
sample_block_factor <- function(Z, init = NULL, levels = 3L, grid = 50L, positive = FALSE,
                                sweeps = 200L, burnin = 100L, thin = 5L, merge_split = NULL,
                                chains = 1L, cores = NULL, verbose = FALSE, layers = NULL,
                                spike = 0) {
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z))) {
    stop("Z must be a finite numeric matrix", call. = FALSE)
  }
  N <- nrow(Z); d <- ncol(Z)
  if (N < 2L || d < 2L) stop("Z needs at least 2 rows and 2 columns", call. = FALSE)
  count_prior <- identical(spike, "count")
  if (count_prior) {
    spike_p <- 0
  } else {
    if (!is.numeric(spike) || length(spike) != 1L || is.na(spike) || spike < 0 || spike >= 1) {
      stop("spike must be \"count\" or a number in [0, 1)", call. = FALSE)
    }
    spike_p <- as.numeric(spike)
  }
  if (!is.null(layers) && (count_prior || spike_p > 0) && as.integer(grid) %% 2L == 1L) {
    stop("with layers and a spike, grid must be even (an odd grid has a point at zero)", call. = FALSE)
  }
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
                                   isTRUE(verbose), layer_sizes,
                                   if (is.null(layers)) 0 else spike_p,
                                   !is.null(layers) && count_prior)
    if (is.null(layer_names)) {
      out$loadings <- as.numeric(out$loadings)
      out$levels <- lapply(out$levels, function(lv) { lv$a <- as.numeric(lv$a); lv })
    } else {
      colnames(out$loadings) <- layer_names
      out$levels <- lapply(out$levels, function(lv) { colnames(lv$a) <- layer_names; lv })
    }
    out$sample_loadings <- lapply(out$samples, function(s) {
      m <- s$loadings
      dimnames(m) <- list(rownames(Z), if (is.null(layer_names)) "loading" else layer_names)
      m
    })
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
                 spike = if (is.null(layer_names)) NULL else spike,
                 layer_sizes = if (is.null(layer_names)) NULL else stats::setNames(layer_sizes, layer_names)),
            class = "block_factor_posterior")
}

#' Labels from a block-factor posterior
#'
#' @param x A `block_factor_posterior`.
#' @param level Level (1 = blocks of items).
#' @param chain Chain index. With `sample = "consensus"` it may be several
#'   chains, or `"all"`: the consensus is then taken over the kept samples
#'   of those chains together.
#' @param sample Sample index within the chain (default: the last), or
#'   `"consensus"` for the consensus partition: the maximum marginal labels
#'   after aligning the samples ([partition_mode_state()]). Chains of this
#'   model rarely visit each other's partitions, so the consensus pooled
#'   over chains is more reproducible than that of any one chain.
#' @return Integer labels, one per item: `1..B`, in order of first
#'   appearance.
#' @export
block_factor_labels <- function(x, level = 1L, chain = 1L, sample = NULL) {
  stopifnot(inherits(x, "block_factor_posterior"))
  if (identical(chain, "all")) chain <- seq_along(x$chains)
  if (!is.numeric(chain) || !length(chain) || anyNA(chain) || any(chain < 1) ||
      any(chain > length(x$chains)) || any(chain != floor(chain))) {
    stop("chain must be chain indices or \"all\"", call. = FALSE)
  }
  if (length(chain) > 1L && !identical(sample, "consensus")) {
    stop("several chains need sample = \"consensus\"", call. = FALSE)
  }
  s <- unlist(lapply(x$chains[chain], `[[`, "samples"), recursive = FALSE)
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

#' Posterior loadings of items on their block's factor
#'
#' Summarizes the item loadings of a block-factor posterior for a given
#' partition of the items: how strongly each item follows the latent factor
#' of its block, per layer.
#'
#' @details
#' The sampler keeps the loadings of every kept sweep, but blocks are
#' relabelled between sweeps, an item can sit in another block for a while,
#' and a factor and all its loadings can change sign together. So for every
#' kept sweep and every block of `labels`, the sampled block holding most of
#' the block's items stands for it. An item in that sampled block
#' contributes its loading, with the sign of the factor aligned between
#' sweeps; an item outside it contributes zero, since in that sweep it does
#' not follow the block's factor. Averages run over all kept sweeps of the
#' chosen chains.
#'
#' The sign of a factor is arbitrary, so the signs within a block and layer
#' are only meaningful relative to each other. With `reference`, each block
#' and layer is oriented to correlate positively with it.
#'
#' @param x A `block_factor_posterior`.
#' @param labels Partition of the items to report on (one label per item,
#'   `NA` for items to leave out). Default: the consensus partition of the
#'   first chain.
#' @param chains Chains to average over (default: all).
#' @param reference Optional numeric matrix, items x layers (or a vector for
#'   one layer): the loadings of each block and layer are oriented to
#'   correlate positively with it.
#' @return A list of items x layers matrices: `loading` (posterior mean of
#'   the signed loading), `loading_sq` (posterior mean of the squared
#'   loading, the share of the item's variance that the block's factor
#'   explains), `active` (share of kept sweeps in which the item was in the
#'   sampled block standing for its block with a non-zero loading in that
#'   layer: with layers and a spike, the posterior probability that the item
#'   follows the block's factor in the layer), and the vector `membership` (share of kept sweeps in which
#'   the item was in the sampled block standing for its block). Items with
#'   `NA` labels, or alone in their block, are `NA`.
#' @export
block_factor_loadings <- function(x, labels = NULL, chains = NULL, reference = NULL) {
  stopifnot(inherits(x, "block_factor_posterior"))
  N <- length(x$chains[[1L]]$blocks)
  if (is.null(labels)) labels <- block_factor_labels(x, level = 1L, chain = 1L, sample = "consensus")
  if (length(labels) != N) stop("labels must have one entry per item", call. = FALSE)
  if (is.null(chains)) chains <- seq_along(x$chains)
  sl <- unlist(lapply(x$chains[chains], `[[`, "sample_loadings"), recursive = FALSE)
  ids <- unlist(lapply(x$chains[chains], function(ch) lapply(ch$samples, function(m) m[, 1L])),
                recursive = FALSE)
  if (!length(sl) || is.null(sl[[1L]])) {
    stop("the posterior holds no sampled loadings (kept sweeps are needed)", call. = FALSE)
  }
  nl <- ncol(sl[[1L]])
  if (!is.null(reference)) {
    reference <- as.matrix(reference)
    if (nrow(reference) != N || ncol(reference) != nl) {
      stop("reference must be items x layers", call. = FALSE)
    }
  }
  groups <- split(seq_len(N), labels)
  groups <- groups[lengths(groups) >= 2L]
  n_s <- length(sl)
  # the sampled block standing for each block of `labels`, per kept sweep
  inside <- lapply(groups, function(idx) {
    lapply(ids, function(id) {
      tab <- table(id[idx])
      idx[id[idx] == as.numeric(names(tab)[which.max(tab)])]
    })
  })
  sq <- matrix(NA_real_, N, nl, dimnames = dimnames(sl[[1L]]))
  mean_l <- active <- sq
  member <- rep(NA_real_, N)
  for (g in seq_along(groups)) {
    idx <- groups[[g]]
    member[idx] <- 0
    acc_sq <- acc_on <- matrix(0, length(idx), nl)
    for (s in seq_len(n_s)) {
      inn <- inside[[g]][[s]]
      if (length(inn) < 2L) next
      pos <- match(inn, idx)
      v <- sl[[s]][inn, , drop = FALSE]
      acc_sq[pos, ] <- acc_sq[pos, ] + v^2
      acc_on[pos, ] <- acc_on[pos, ] + (v != 0)
      member[inn] <- member[inn] + 1
    }
    sq[idx, ] <- acc_sq / n_s
    active[idx, ] <- acc_on / n_s
    # signed mean: align the factor's sign between sweeps, per layer, first to
    # the first usable sweep and then to the mean of that pass
    for (q in seq_len(nl)) {
      ref <- NULL
      for (pass in 1:2) {
        acc <- numeric(length(idx))
        for (s in seq_len(n_s)) {
          inn <- inside[[g]][[s]]
          if (length(inn) < 2L) next
          pos <- match(inn, idx)
          v <- sl[[s]][inn, q]
          if (is.null(ref)) { ref <- numeric(length(idx)); ref[pos] <- v }
          if (sum(v * ref[pos]) < 0) v <- -v
          acc[pos] <- acc[pos] + v
        }
        ref <- acc
      }
      m <- acc / n_s
      if (!is.null(reference)) {
        r <- reference[idx, q]
        ok <- is.finite(r)
        if (any(ok) && sum(m[ok] * r[ok]) < 0) m <- -m
      }
      mean_l[idx, q] <- m
    }
  }
  member <- member / n_s
  names(member) <- rownames(sq)
  list(loading = mean_l, loading_sq = sq, active = active, membership = member)
}
