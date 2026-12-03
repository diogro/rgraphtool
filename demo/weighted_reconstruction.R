# Cookbook demo: weighted network reconstruction from counts. A latent
# multigraph with integer weights under a bipartite nested SBM, observed
# through counts on repeated sampling occasions (rgraphtool extension, not in
# graph-tool 3.9).

library(rgraphtool)
set.seed(42)

cat("=== 1. A weighted bipartite network and its counts ===\n")
n1 <- 24L; n2 <- 30L
g1 <- rep(1:3, each = n1 / 3L); g2 <- rep(1:3, each = n2 / 3L)
rate <- outer(g1, g2, function(a, b) ifelse(a == b, 2.5, 0.05))
w_true <- matrix(stats::rpois(n1 * n2, rate), n1, n2)     # latent weights

# every cross-type dyad is looked for on 4 occasions of unequal exposure
g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
dy <- as.matrix(expand.grid(seq_len(n1), n1 + seq_len(n2))); dimnames(dy) <- NULL
w <- w_true[cbind(dy[, 1L], dy[, 2L] - n1)]
rows <- rep(seq_len(nrow(dy)), each = 4L)
occ <- rep(1:4, nrow(dy))
eps <- stats::runif(length(rows), 0.1, 0.6)
phi_true <- 1.5; q_true <- 0.03
# a link gives overdispersed counts with mean w * exposure, a non-link rare false positives
n <- ifelse(w[rows] > 0, stats::rnbinom(length(rows), size = phi_true, mu = w[rows] * eps),
            stats::rpois(length(rows), q_true * eps))
cat(sprintf("%d x %d vertices, %d of %d dyads linked, %d dyad-occasions, %d events\n",
            n1, n2, sum(w > 0), length(w), length(n), sum(n)))

cat("\n=== 2. Reconstruction with the negative binomial family ===\n")
m <- dyad_measurement("negbin", dy[rows, ], count = n, exposure = eps, occasion = occ,
                      shape = phi_true, fp_rate = q_true)
st <- latent_poisson_block_state(g, m, type = "type")
rec <- reconstruct_network(st, nsamples = 150L, burnin = 150L)
mm <- multiplicity_marginals(rec)            # one row per dyad, in the order of m$dyads
N <- as.numeric(rowsum(n, rows)); E <- as.numeric(rowsum(eps, rows))
ev_rec <- evaluate_edge_prediction(mm$p_edge, as.integer(w > 0))
ev_raw <- evaluate_edge_prediction(as.numeric(N > 0), as.integer(w > 0))
cat(sprintf("Link ROC-AUC: posterior %.3f, recorded at least once %.3f\n", ev_rec$roc_auc, ev_raw$roc_auc))
rmse <- function(x) sqrt(mean((x - w)^2))
cat(sprintf("Weight RMSE: posterior mean %.3f, events / exposure %.3f\n", rmse(mm$mean_w), rmse(N / E)))
cat(sprintf("Linked dyads never recorded: %d, mean posterior P(link) %.2f (unlinked: %.2f)\n",
            sum(w > 0 & N == 0), mean(mm$p_edge[w > 0 & N == 0]), mean(mm$p_edge[w == 0 & N == 0])))

# exact conditional distribution of the weights given the final state
pm <- edge_multiplicity_probabilities(rec$state, dy, w_max = 30L)
cdf <- t(apply(pm, 1L, cumsum))
lo <- apply(cdf, 1L, function(x) which(x >= 0.05)[1L] - 1L)
hi <- apply(cdf, 1L, function(x) which(x >= 0.95)[1L] - 1L)
cat(sprintf("Central 90%% conditional intervals cover the true weight in %.0f%% of dyads\n",
            100 * mean(w >= lo & w <= hi)))

cat("\n=== 3. An outer loop for the shape: set_dyad_measurement() ===\n")
# Metropolis steps on log(shape) with a flat prior, alternated with sweeps of
# the network. The measurement term is all that changes with the shape.
st <- set_dyad_measurement(rec$state, shape = 6)          # start away from the truth
phi <- numeric(60L)
for (it in seq_along(phi)) {
  st <- reconstruct_network(st, nsamples = 1L, burnin = 1L, init_sbm = FALSE)$state
  ll <- -uncertain_description_length(st, sbm = FALSE)
  new <- st$measurement$args$shape * exp(stats::rnorm(1L, 0, 0.25))
  st_new <- set_dyad_measurement(st, shape = new)
  ll_new <- -uncertain_description_length(st_new, sbm = FALSE)
  if (log(stats::runif(1L)) < ll_new - ll + log(new) - log(st$measurement$args$shape)) st <- st_new
  phi[it] <- st$measurement$args$shape
}
cat(sprintf("Shape: started at 6, posterior median %.2f over the last 40 steps (true %.1f)\n",
            stats::median(phi[21:60]), phi_true))
