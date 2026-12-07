# The rgraphtool side of edge_count_prior.py. Usage: Rscript edge_count_prior.R [lib]
a <- commandArgs(TRUE); suppressMessages(if (length(a)) library(rgraphtool, lib.loc = a[1]) else library(rgraphtool))
b <- c(1L,1L,1L,2L,2L,2L,3L); bs <- list(b, c(1L,1L,2L), c(1L,1L))
for (d in c(FALSE, TRUE)) for (nest in c(FALSE, TRUE)) {
  g <- graph_create(7L, directed = d)
  graph_add_edges(g, rbind(c(1,2),c(2,3),c(3,1),c(4,5),c(5,6),c(6,4),c(3,4)),
                  properties = list(n = c(3,3,2,4,3,2,1), x = c(3,2,2,4,3,1,1)))
  st <- measured_block_state(g, n = "n", x = "x", n_default = 2L, x_default = 0L,
                             fn_params = list(alpha = 1.5, beta = 2.5), fp_params = list(mu = 1.2, nu = 3.0),
                             nested = nest, blocks = if (nest) bs else b, degree_corrected = TRUE, self_loops = FALSE)
  for (kind in c("none", "uniform", "zipf", "log-star", "poisson", "geometric")) {
    s <- set_edge_count_prior(st, kind, aE = 2.5)
    p <- edge_probabilities(s, rbind(c(1L, 4L), c(3L, 4L)), log = TRUE)
    cat(sprintf("d=%d nest=%d %s S=%.9f p03=%.9f p23=%.9f\n", d, nest, kind, uncertain_description_length(s), p[1], p[2]))
  }
}
