# ggplot2 versions of the base-graphics figures: plot_hierarchy(),
# plot_marginals() and plot_bipartite(). They take the same arguments, draw
# the same layout, and return a ggplot object, so legends and labels can be
# added with `+`.

require_ggplot2 <- function(fn) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(sprintf("Package 'ggplot2' is required for %s(); install it or use the base-graphics version",
                 fn), call. = FALSE)
  }
  invisible(TRUE)
}

# Base line widths (lwd) and point sizes (cex) in ggplot2 units.
lwd_to_linewidth <- function(lwd) lwd * 0.36
cex_to_size <- function(cex) cex * 1.7

# Points along a uniform cubic B-spline with clamped ends: the curve starts at
# the first control point, ends at the last, and is pulled towards the ones in
# between, as graphics::xspline(shape = 1) does.
bspline_path <- function(ctrl, n = 12L) {
  k <- nrow(ctrl)
  if (k <= 2L) return(ctrl)
  P <- rbind(ctrl[1L, ], ctrl[1L, ], ctrl, ctrl[k, ], ctrl[k, ])
  t <- seq(0, 1, length.out = n + 1L)[-(n + 1L)]
  basis <- cbind((1 - t)^3, 3 * t^3 - 6 * t^2 + 4, -3 * t^3 + 3 * t^2 + 3 * t + 1, t^3) / 6
  seg <- nrow(P) - 3L
  out <- vector("list", seg)
  for (s in seq_len(seg)) out[[s]] <- basis %*% P[s:(s + 3L), , drop = FALSE]
  rbind(do.call(rbind, out), ctrl[k, ])
}

#' @noRd
#' @export
ggplot_hierarchy <- function(state, beta = 0.8, vertex_col = NULL,
                             edge_col = grDevices::adjustcolor("grey30", 0.25),
                             vertex_cex = 0.6, show_tree = TRUE, main = NULL,
                             tree_col = "#729fcf", tree_leaves = FALSE, tree_lwd = 2.4,
                             edge_lwd = 1,
                             arc_level = NULL, arc_col = NULL, arc_labels = TRUE,
                             arc_radius = 1.06, arc_lwd = 5, arc_label_cex = 0.8,
                             arc_label_radius = arc_radius + 0.05,
                             edge_panel = NULL, panel_ncol = NULL, size_scale = NULL) {
  require_ggplot2("ggplot_hierarchy")
  if (utils::packageVersion("ggplot2") < "3.5.0") {
    stop("ggplot_hierarchy() needs ggplot2 3.5.0 or later", call. = FALSE)
  }
  layout <- hierarchy_layout(state)
  if (!is.numeric(beta) || length(beta) != 1L || is.na(beta) || beta < 0 || beta > 1) {
    stop("beta must be a number between 0 and 1", call. = FALSE)
  }
  groups0 <- layout$levels[[1]]
  n <- nrow(layout$vertices)
  default_vertex_col <- is.null(vertex_col)
  if (default_vertex_col) {
    vertex_col <- grDevices::hcl.colors(max(groups0), "Dynamic")[groups0]
  }
  vertex_col <- rep_len(vertex_col, n)
  arcs <- hierarchy_arc_spec(layout, arc_level, arc_col, arc_labels, default_vertex_col)
  lim <- 1.05
  if (!is.null(arcs)) {
    lim <- max(lim, arc_radius + 0.05, if (!all(is.na(arcs$label))) arc_label_radius + 0.2)
  }

  edges <- graph_edges(state$graph)
  edges <- edges[edges[, 1] != edges[, 2], , drop = FALSE]
  ne <- nrow(edges)
  edge_col <- rep_len(edge_col, ne)
  edge_lwd <- rep_len(as.numeric(edge_lwd), ne)
  if (!is.null(edge_panel)) {
    if (length(edge_panel) != ne) {
      stop("edge_panel must have one value per edge (self-loops excluded)", call. = FALSE)
    }
    edge_panel <- if (is.factor(edge_panel)) edge_panel else factor(edge_panel)
  }
  # ggplot2 sizes are absolute: they do not shrink with the panel as the base
  # version's do. With several panels each circle is smaller, so lines, points
  # and labels shrink with the number of panels across or down.
  if (is.null(size_scale)) {
    size_scale <- 1
    if (!is.null(edge_panel)) {
      n_pan <- nlevels(edge_panel)
      nc <- if (is.null(panel_ncol)) grDevices::n2mfrow(n_pan)[1L] else min(panel_ncol, n_pan)
      nr <- ceiling(n_pan / nc)
      size_scale <- max(0.35, max(nc, nr)^-0.75)
    }
  } else if (!is.numeric(size_scale) || length(size_scale) != 1L || is.na(size_scale) ||
             size_scale <= 0) {
    stop("size_scale must be NULL or a positive number", call. = FALSE)
  }
  # text shrinks less than lines, so it stays legible
  text_scale <- sqrt(size_scale)
  edge_lwd <- edge_lwd * size_scale
  tree_lwd <- tree_lwd * size_scale
  arc_lwd <- arc_lwd * size_scale
  vertex_cex <- vertex_cex * size_scale

  # colours and widths travel with the rows (as identity aesthetics), so the
  # layers can be repeated across panels
  x <- y <- xend <- yend <- id <- label <- col <- lw <- hj <- vj <- NULL
  p <- ggplot2::ggplot()
  if (ne > 0L) {
    # thin edges first, so the heavy ones stay on top
    paths <- lapply(order(edge_lwd), function(i) {
      xy <- bspline_path(bundle_path(layout, edges[i, 1], edges[i, 2], beta))
      data.frame(id = i, x = xy[, 1], y = xy[, 2])
    })
    paths <- do.call(rbind, paths)
    paths$id <- factor(paths$id, levels = unique(paths$id))
    idx <- as.integer(as.character(paths$id))
    paths$col <- edge_col[idx]
    paths$lw <- lwd_to_linewidth(edge_lwd[idx])
    # edges carry their panel; every other layer is repeated in all panels
    if (!is.null(edge_panel)) paths$panel <- edge_panel[idx]
    p <- p + ggplot2::geom_path(
      data = paths, lineend = "round",
      mapping = ggplot2::aes(x = x, y = y, group = id, colour = I(col), linewidth = I(lw))
    )
  }
  if (!is.null(edge_panel)) {
    if (ne == 0L) {
      p <- p + ggplot2::geom_blank(data = data.frame(panel = factor(levels(edge_panel),
                                                                    levels = levels(edge_panel))))
    }
    p <- p + ggplot2::facet_wrap(~panel, ncol = panel_ncol, drop = FALSE)
  }
  if (isTRUE(show_tree)) {
    depth <- length(layout$groups)
    links <- list()
    for (j in seq_len(depth)) {
      if (j == 1L && !isTRUE(tree_leaves)) next
      child <- if (j == 1L) layout$vertices else layout$groups[[j - 1L]]
      parent_index <- if (j == 1L) groups0 else layout$levels[[j]]
      links[[length(links) + 1L]] <- cbind(child, layout$groups[[j]][parent_index, , drop = FALSE])
    }
    links <- do.call(rbind, links)
    nodes <- as.data.frame(do.call(rbind, layout$groups))
    names(nodes) <- c("x", "y")
    halo <- grDevices::adjustcolor("white", 0.85)
    if (length(links)) {
      ldf <- data.frame(x = links[, 1], y = links[, 2], xend = links[, 3], yend = links[, 4])
      p <- p +
        ggplot2::geom_segment(data = ldf, linewidth = lwd_to_linewidth(tree_lwd * 2.2), colour = halo,
                              mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend)) +
        ggplot2::geom_segment(data = ldf, linewidth = lwd_to_linewidth(tree_lwd),
                              colour = grDevices::adjustcolor(tree_col, 0.85),
                              mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend))
    }
    p <- p + ggplot2::geom_point(
      data = nodes, mapping = ggplot2::aes(x = x, y = y), shape = 22,
      size = cex_to_size(0.6 + 0.4 * tree_lwd) * 0.8, colour = halo,
      fill = grDevices::adjustcolor(tree_col, 0.95), stroke = 0.3
    )
  }
  vdf <- data.frame(x = layout$vertices[, 1], y = layout$vertices[, 2], col = vertex_col)
  p <- p + ggplot2::geom_point(data = vdf, mapping = ggplot2::aes(x = x, y = y, colour = I(col)),
                               size = cex_to_size(vertex_cex))
  if (!is.null(arcs)) {
    adf <- do.call(rbind, lapply(seq_len(nrow(arcs)), function(k) {
      a <- seq(arcs$start[k], arcs$end[k],
               length.out = max(2L, ceiling((arcs$end[k] - arcs$start[k]) * 60)))
      data.frame(id = k, x = arc_radius * cos(a), y = arc_radius * sin(a), col = arcs$col[k])
    }))
    p <- p + ggplot2::geom_path(data = adf, linewidth = lwd_to_linewidth(arc_lwd), lineend = "butt",
                                mapping = ggplot2::aes(x = x, y = y, group = id, colour = I(col)))
    lab <- arcs[!is.na(arcs$label), , drop = FALSE]
    if (nrow(lab) > 0L) {
      ldf <- data.frame(x = arc_label_radius * cos(lab$mid), y = arc_label_radius * sin(lab$mid),
                        label = lab$label, hj = (1 - cos(lab$mid)) / 2, vj = (1 - sin(lab$mid)) / 2)
      p <- p + ggplot2::geom_text(
        data = ldf, mapping = ggplot2::aes(x = x, y = y, label = label, hjust = hj, vjust = vj),
        size = 3.9 * arc_label_cex * text_scale, colour = "#1F2937", check_overlap = TRUE
      )
    }
    layout$arcs <- arcs
  }
  p <- p +
    ggplot2::coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim), clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5,
                                                      margin = ggplot2::margin(b = 6)),
                   strip.text = ggplot2::element_text(face = "bold", size = 10,
                                                      margin = ggplot2::margin(b = 4)),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))
  if (!is.null(main)) p <- p + ggplot2::labs(title = main)
  layout$size_scale <- size_scale
  attr(p, "graph_layout") <- layout
  p
}

#' @noRd
#' @export
ggplot_marginals <- function(graph, mode, positions = NULL, radius = 0.04, palette = NULL,
                             edge_col = grDevices::adjustcolor("grey40", 0.35),
                             border = "grey20", labels = NULL, label_cex = 0.65, main = NULL) {
  require_ggplot2("ggplot_marginals")
  inp <- marginals_inputs(graph, mode, positions, radius, palette)
  n <- inp$n
  probs <- inp$probs
  positions <- inp$positions
  palette <- inp$palette
  nseg <- 36L
  pies <- vector("list", n)
  for (v in seq_len(n)) {
    pr <- probs[v, ]
    nz <- which(pr > 1e-6)
    if (length(nz) == 0L) next
    pr_nz <- pr[nz] / sum(pr[nz])
    starts <- c(0, cumsum(pr_nz)[-length(pr_nz)]) * 2 * pi
    ends <- cumsum(pr_nz) * 2 * pi
    pies[[v]] <- do.call(rbind, lapply(seq_along(nz), function(i) {
      k <- max(2L, ceiling(nseg * pr_nz[i]))
      ang <- seq(starts[i], ends[i], length.out = k + 1L)
      whole <- length(nz) == 1L
      px <- unname(positions[v, 1])
      py <- unname(positions[v, 2])
      data.frame(pid = paste(v, nz[i]), block = nz[i],
                 x = c(if (!whole) px, px + radius * cos(ang)),
                 y = c(if (!whole) py, py + radius * sin(ang)), row.names = NULL)
    }))
  }
  pies <- do.call(rbind, pies)
  x <- y <- xend <- yend <- pid <- block <- label <- NULL
  p <- ggplot2::ggplot()
  edges <- graph_edges(graph)
  edges <- edges[edges[, 1] != edges[, 2], , drop = FALSE]
  if (nrow(edges) > 0L) {
    edf <- data.frame(x = positions[edges[, 1], 1], y = positions[edges[, 1], 2],
                      xend = positions[edges[, 2], 1], yend = positions[edges[, 2], 2],
                      row.names = NULL)
    p <- p + ggplot2::geom_segment(data = edf, colour = edge_col, linewidth = 0.3,
                                   mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend))
  }
  if (!is.null(pies)) {
    pies$block <- factor(pies$block, levels = seq_len(ncol(probs)))
    p <- p + ggplot2::geom_polygon(
      data = pies, mapping = ggplot2::aes(x = x, y = y, group = pid, fill = block),
      colour = border, linewidth = 0.25
    ) + ggplot2::scale_fill_manual(values = stats::setNames(palette[seq_len(ncol(probs))],
                                                             seq_len(ncol(probs))),
                                   drop = TRUE, name = "Group")
  }
  if (!is.null(labels)) {
    ldf <- data.frame(x = positions[, 1], y = positions[, 2] + radius * 1.3,
                      label = as.character(labels), row.names = NULL)
    ldf <- ldf[!is.na(ldf$label) & nzchar(ldf$label), , drop = FALSE]
    p <- p + ggplot2::geom_text(data = ldf, mapping = ggplot2::aes(x = x, y = y, label = label),
                                size = 3.9 * label_cex, vjust = 0)
  }
  pad <- 1 + 2 * radius
  p <- p +
    ggplot2::coord_equal(xlim = c(-pad, pad), ylim = c(-pad, pad), clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
  if (!is.null(main)) p <- p + ggplot2::labs(title = main)
  attr(p, "graph_layout") <- list(positions = positions, probabilities = probs, palette = palette)
  p
}

#' @noRd
#' @export
ggplot_bipartite <- function(state, type = c("matrix", "meso", "network"), level = 1L,
                             weight = NULL, main = NULL, palette = NULL,
                             block_border = "#222222") {
  require_ggplot2("ggplot_bipartite")
  type <- match.arg(type)
  if (!inherits(state, "rgraphtool_bipartite_block_state") &&
      !inherits(state, "rgraphtool_nested_bipartite_block_state")) {
    stop("state must be a bipartite or nested bipartite block state", call. = FALSE)
  }
  mem <- bipartite_membership(state, level = level)
  b_row <- mem[[1L]]
  b_col <- mem[[2L]]
  dl <- state$dim_labels
  x <- y <- xend <- yend <- value <- label <- frac <- NULL
  title_theme <- ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                                plot.title.position = "plot")

  if (type == "matrix") {
    mat <- as_incidence_matrix(state$graph, type = state$type, weight = weight)
    ord_r <- order(b_row)
    ord_c <- order(b_col)
    mat_ord <- mat[ord_r, ord_c, drop = FALSE]
    nr <- nrow(mat_ord)
    nc <- ncol(mat_ord)
    if (is.null(palette)) {
      palette <- c("#ffffff", grDevices::hcl.colors(32L, "YlGnBu", rev = TRUE))
    }
    if (is.null(main)) {
      main <- sprintf("Bipartite incidence matrix (%s: %d blocks, %s: %d blocks)",
                      dl[1L], max(b_row, 0L), dl[2L], max(b_col, 0L))
    }
    df <- data.frame(x = rep(seq_len(nc), each = nr), y = nr + 1L - rep(seq_len(nr), times = nc),
                     value = as.vector(mat_ord))
    cuts_c <- which(diff(b_col[ord_c]) != 0L) + 0.5
    cuts_r <- nr + 1L - (which(diff(b_row[ord_r]) != 0L) + 0.5)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, fill = value)) +
      ggplot2::geom_raster() +
      ggplot2::scale_fill_gradientn(colours = palette, name = if (is.null(weight)) "Edges" else "Weight") +
      ggplot2::geom_vline(xintercept = cuts_c, colour = block_border, linewidth = 0.6) +
      ggplot2::geom_hline(yintercept = cuts_r, colour = block_border, linewidth = 0.6) +
      ggplot2::scale_x_continuous(expand = c(0, 0), breaks = NULL) +
      ggplot2::scale_y_continuous(expand = c(0, 0), breaks = NULL) +
      ggplot2::labs(title = main, x = dl[2L], y = dl[1L]) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.border = ggplot2::element_rect(colour = block_border, fill = NA,
                                                          linewidth = 0.6),
                     panel.grid = ggplot2::element_blank()) + title_theme
    attr(p, "graph_layout") <- list(matrix = mat_ord, row_order = ord_r, col_order = ord_c)
    return(p)
  }

  if (type == "meso") {
    dens <- bipartite_block_matrix(state, level = level, normalize = "density")
    counts <- bipartite_edge_counts(state, level = level)
    B0 <- nrow(dens)
    B1 <- ncol(dens)
    n_row <- as.numeric(tabulate(b_row, nbins = B0))
    n_col <- as.numeric(tabulate(b_col, nbins = B1))
    y0 <- if (B0 == 1L) 0.5 else seq(0.9, 0.1, length.out = B0)
    y1 <- if (B1 == 1L) 0.5 else seq(0.9, 0.1, length.out = B1)
    if (is.null(main)) main <- sprintf("Bipartite mesoscale blocks (%s vs %s)", dl[1L], dl[2L])
    max_d <- max(dens, 1e-12)
    keep <- which(counts > 0, arr.ind = TRUE)
    edf <- data.frame(x = 0.22, y = y0[keep[, 1L]], xend = 0.78, yend = y1[keep[, 2L]],
                      frac = dens[keep] / max_d)
    p <- ggplot2::ggplot()
    if (nrow(edf) > 0L) {
      p <- p + ggplot2::geom_segment(
        data = edf, mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
        colour = grDevices::adjustcolor("#3c5488", alpha.f = 1),
        alpha = 0.25 + 0.7 * edf$frac, linewidth = lwd_to_linewidth(0.8 + 5.5 * edf$frac)
      )
    }
    rdf <- data.frame(x = 0.22, y = y0, label = sprintf("%s %d (n=%d)", dl[1L], seq_len(B0), n_row))
    cdf <- data.frame(x = 0.78, y = y1, label = sprintf("%s %d (n=%d)", dl[2L], seq_len(B1), n_col))
    p <- p +
      ggplot2::geom_point(data = rdf, mapping = ggplot2::aes(x = x, y = y), shape = 21,
                          fill = "#e64b35", colour = "#222222",
                          size = cex_to_size(1.6 + 2.5 * sqrt(n_row / max(n_row, 1)))) +
      ggplot2::geom_point(data = cdf, mapping = ggplot2::aes(x = x, y = y), shape = 22,
                          fill = "#00a087", colour = "#222222",
                          size = cex_to_size(1.6 + 2.5 * sqrt(n_col / max(n_col, 1)))) +
      ggplot2::geom_text(data = rdf, mapping = ggplot2::aes(x = x - 0.08, y = y, label = label),
                         hjust = 1, size = 3.3) +
      ggplot2::geom_text(data = cdf, mapping = ggplot2::aes(x = x + 0.08, y = y, label = label),
                         hjust = 0, size = 3.3) +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
      ggplot2::labs(title = main) + ggplot2::theme_void() + title_theme
    attr(p, "graph_layout") <- list(density = dens, counts = counts)
    return(p)
  }

  rows <- which(state$type == 0L)
  cols <- which(state$type == 1L)
  ord_r <- order(b_row)
  ord_c <- order(b_col)
  pos <- matrix(0, nrow = length(state$type), ncol = 2L)
  pos[rows[ord_r], 1L] <- 0.15
  pos[rows[ord_r], 2L] <- if (length(rows) == 1L) 0.5 else seq(0.95, 0.05, length.out = length(rows))
  pos[cols[ord_c], 1L] <- 0.85
  pos[cols[ord_c], 2L] <- if (length(cols) == 1L) 0.5 else seq(0.95, 0.05, length.out = length(cols))
  B0 <- max(b_row, 1L)
  B1 <- max(b_col, 1L)
  pal0 <- grDevices::hcl.colors(max(B0, 2L), "Warm")[seq_len(B0)]
  pal1 <- grDevices::hcl.colors(max(B1, 2L), "Cold")[seq_len(B1)]
  vcol <- character(length(state$type))
  vcol[rows] <- pal0[b_row]
  vcol[cols] <- pal1[b_col]
  if (is.null(main)) main <- sprintf("Bipartite network (%s vs %s)", dl[1L], dl[2L])
  edges <- graph_edges(state$graph)
  edf <- data.frame(x = pos[edges[, 1], 1], y = pos[edges[, 1], 2],
                    xend = pos[edges[, 2], 1], yend = pos[edges[, 2], 2])
  vdf <- data.frame(x = pos[, 1], y = pos[, 2])
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edf, mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                          colour = grDevices::adjustcolor("#444444", alpha.f = 0.35),
                          linewidth = 0.3) +
    ggplot2::geom_point(data = vdf, mapping = ggplot2::aes(x = x, y = y), colour = vcol, size = 1.8) +
    ggplot2::annotate("text", x = c(0.15, 0.85), y = 1.02, label = dl, fontface = "bold", size = 3.5) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.04), clip = "off") +
    ggplot2::labs(title = main) + ggplot2::theme_void() + title_theme
  attr(p, "graph_layout") <- pos
  p
}
