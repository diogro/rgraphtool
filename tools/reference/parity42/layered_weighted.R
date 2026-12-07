a <- commandArgs(TRUE); suppressMessages(library(rgraphtool, lib.loc = a[1]))
edges <- rbind(c(1,2),c(1,2),c(1,2),c(1,1),c(2,3),c(3,4),c(3,4),c(4,5),c(4,6),c(5,6),c(5,5),c(2,5),c(7,8),c(8,9),c(9,7),c(1,9))
ec <- c(1,1,2,1,1,2,2,1,3,3,3,1,4,4,4,2)
w <- c(0.3,1.2,0.8,2.1,0.4,1.5,0.2,0.9,1.1,0.6,2.0,0.05,1.7,0.3,0.9,1.4)
b <- c(1L,1L,2L,2L,3L,3L,3L,1L,2L,3L)
for (tp in c("real-exponential", "real-normal")) for (d in c(FALSE, TRUE)) {
  g <- graph_add_edges(graph_create(10L, directed = d), edges, properties = list(layer = as.integer(ec), w = w))
  pr <- if (tp == "real-normal") list(m0 = 0.2, k0 = 1.0, v0 = 1.5, nu0 = 3.0) else list(alpha = 1.0, beta = 0.8)
  ws <- weighted_block_state(g, weights = "w", types = tp, params = pr, blocks = b); bs <- block_state(g, blocks = b)
  out <- sprintf("W-B=%.6f", weighted_description_length(ws) - description_length(bs))
  for (indep in c(FALSE, TRUE)) {
    lw <- layered_block_state(g, layers = "layer", independent = indep, blocks = b, weights = "w", types = tp, params = pr)
    l <- layered_block_state(g, layers = "layer", independent = indep, blocks = b)
    out <- c(out, sprintf("indep%d: LW=%.6f L=%.6f LW-L=%.6f", indep, layered_description_length(lw), layered_description_length(l), layered_description_length(lw) - layered_description_length(l)))
  }
  cat("R ", tp, as.integer(d), out, "\n")
}
