a <- commandArgs(TRUE); suppressMessages(library(rgraphtool, lib.loc = a[1]))
f <- function(v) paste(sprintf("%.6f", as.numeric(v)[1:min(8, length(v))]), collapse = " ")
for (d in 0:1) {
  e <- as.matrix(read.csv(sprintf("%s/rg_e%d.csv", a[2], d), header = FALSE)) + 1L; w <- scan(sprintf("%s/rg_w%d.csv", a[2], d), quiet = TRUE)
  g <- graph_create(40L, directed = d == 1); graph_add_edges(g, e, properties = list(w = w)); k <- paste0("d", d)
  p <- function(key, expr) cat(k, key, tryCatch(f(expr), error = function(e) paste("ERR", conditionMessage(e))), "\n")
  p("pr", pagerank(g, tol = 1e-13)); p("prw", pagerank(g, weights = "w", tol = 1e-13))
  p("bv", betweenness(g)$vertex); p("bvw", betweenness(g, weights = "w")$vertex)
  p("cl", closeness(g)); p("clw", closeness(g, weights = "w"))
  p("ev", eigenvector_centrality(g, tol = 1e-13)$vector); p("katz", katz_centrality(g, alpha = 0.01, tol = 1e-13))
  p("kcore", kcore_decomposition(g)); p("sa", assortativity(g, "total"))
  b <- (0:39) %% 4 + 1L; p("mod", c(modularity(g, b), modularity(g, b, weights = "w", gamma = 1.5)))
}
