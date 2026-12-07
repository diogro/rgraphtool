suppressMessages(library(rgraphtool, lib.loc = commandArgs(TRUE)[1]))
cat("rgraphtool", as.character(packageVersion("rgraphtool")), "\n")
tri <- rbind(c(0,1),c(1,2),c(2,0),c(2,3))
cases <- list(simple = tri, loop = rbind(tri, c(3,3)), par = rbind(tri, c(0,1)), loop_par = rbind(tri, c(3,3), c(0,1)), isolated = tri)
r <- function(x) paste0("[", paste(format(round(as.numeric(x), 6), nsmall = 1, trim = TRUE), collapse = ", "), "]")
for (name in names(cases)) for (d in c(FALSE, TRUE)) {
  n <- if (name == "isolated") 6L else 4L
  g <- graph_create(n, directed = d); graph_add_edges(g, cases[[name]] + 1L)
  k <- sprintf("%s.d%d", name, as.integer(d))
  tr <- function(key, expr) { v <- tryCatch(r(expr), error = function(e) paste("ERR", conditionMessage(e))); cat(sprintf("%s.%s %s\n", k, key, v)) }
  tr("pr", pagerank(g, tol = 1e-12)); tr("lc", local_clustering(g)); tr("gc", global_clustering(g))
  tr("bv", betweenness(g)$vertex)
  tr("sa", unlist(assortativity(g, "total"))); tr("ca", unlist(assortativity(g, (seq_len(n) - 1L) %% 2L, categorical = TRUE)))
  b <- tryCatch(label_biconnected_components(g), error = function(e) NULL)
  if (!is.null(b)) { cat(k, ".bic names:", paste(names(b), collapse = ","), "\n", sep = ""); str(b) }
  tr("cl", closeness(g))
}
