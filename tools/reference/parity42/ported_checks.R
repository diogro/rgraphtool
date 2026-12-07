# The rgraphtool side of ported_checks.py. Usage: Rscript ported_checks.R [lib]
a <- commandArgs(TRUE); suppressMessages(if (length(a)) library(rgraphtool, lib.loc = a[1]) else library(rgraphtool))
edges <- rbind(c(1,3),c(2,3),c(3,1),c(1,5),c(2,6),c(5,2),c(3,5),c(4,6),c(6,3),c(4,5),c(1,2),c(5,6),c(6,5),c(3,3),c(1,6))
b <- c(1L,1L,2L,2L,3L,3L,4L)
g <- graph_add_edges(graph_create(7L, directed = TRUE), edges)
for (u in list(c(0,1,3,2), c(0,0,2,1), c(2,1,0,3))) for (uniq in c(FALSE, TRUE)) for (dc in c(TRUE, FALSE)) {
  if (uniq && length(unique(u)) < 4) next
  s <- ranked_block_state(g, blocks = b, u = u, distance = TRUE, unique = uniq, degree_corrected = dc)
  cat(sprintf("ranked u=%s uniq=%d dc=%d %.9f %.9f\n", paste(u, collapse = ""), uniq, dc,
              ranked_description_length(s, label_dl = TRUE), ranked_description_length(s, label_dl = FALSE)))
}
edges <- rbind(c(1,2),c(1,2),c(1,2),c(1,1),c(2,3),c(3,4),c(3,4),c(4,5),c(4,6),c(5,6),c(5,5),c(2,5),c(7,8),c(8,9),c(9,7),c(1,9))
ecs <- list(a = c(1,1,2,1,1,2,2,1,3,3,3,1,4,4,4,2), b = rep(1:4, 4), c = rep(1, 16))
for (name in names(ecs)) for (d in c(FALSE, TRUE)) {
  g <- graph_add_edges(graph_create(10L, directed = d), edges, properties = list(layer = as.integer(ecs[[name]])))
  s <- layered_block_state(g, layers = "layer", independent = TRUE, blocks = c(1L,1L,2L,2L,3L,3L,3L,1L,2L,3L), degree_corrected = TRUE)
  cat(sprintf("lmemb %s d=%d %.9f\n", name, d, layered_description_length(s, lmemb = TRUE) - layered_description_length(s, lmemb = FALSE)))
}
