# Weighted Network Reconstruction from Counts

Many networks are observed as counts. A pair of vertices is watched on
several occasions, each with its own exposure (effort, duration, how
active the two vertices were), and the record is the number of
interactions seen each time. Contact counts, message counts and visits
of pollinators to plants are examples. The quantity of interest is then
a weighted network: how strongly each pair interacts, and not only
whether it does.

[`latent_poisson_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
infers that network. The latent network is a multigraph with integer
weights \\w\_{ij} \ge 0\\ under the stochastic block model, flat or
nested and optionally bipartite, and a *measurement* gives the
probability of the records of each dyad given its weight. Every change
of weight is scored against the data, so the posterior carries weights
as well as links. This state is an rgraphtool extension with no
counterpart in graph-tool 3.9. `demo("weighted_reconstruction")` runs
the code of this article.

## 1. A weighted bipartite network and its counts

We simulate a bipartite network of 24 by 30 vertices in three groups per
side. The weight of a dyad is Poisson with mean 2.5 within matching
groups and 0.05 elsewhere.

``` r

set.seed(42)
n1 <- 24L; n2 <- 30L
g1 <- rep(1:3, each = n1 / 3L); g2 <- rep(1:3, each = n2 / 3L)
rate <- outer(g1, g2, function(a, b) ifelse(a == b, 2.5, 0.05))
w_true <- matrix(rpois(n1 * n2, rate), n1, n2)
```

Every cross-type dyad is looked for on four occasions of unequal
exposure. A link gives negative binomial counts with mean \\w\_{ij}
\varepsilon\_{ijt}\\ and shape \\\phi = 1.5\\, i.e. variance \\\mu +
\mu^2 / \phi\\. A dyad without a link gives rare false positives, at
rate \\q = 0.03\\ per unit exposure. The exposures are small, so many
links are never recorded.

``` r

g <- bipartite_graph(matrix(1, n1, n2), weight_mode = "binary")
dy <- as.matrix(expand.grid(seq_len(n1), n1 + seq_len(n2))); dimnames(dy) <- NULL
w <- w_true[cbind(dy[, 1L], dy[, 2L] - n1)]
rows <- rep(seq_len(nrow(dy)), each = 4L)   # one row per dyad and occasion
occ <- rep(1:4, nrow(dy))
eps <- runif(length(rows), 0.1, 0.6)
phi_true <- 1.5; q_true <- 0.03
n <- ifelse(w[rows] > 0, rnbinom(length(rows), size = phi_true, mu = w[rows] * eps),
            rpois(length(rows), q_true * eps))
N <- as.numeric(rowsum(n, rows)); E <- as.numeric(rowsum(eps, rows))
c(dyads = length(w), linked = sum(w > 0), events = sum(n), linked_never_recorded = sum(w > 0 & N == 0))
#>                 dyads                linked                events 
#>                   720                   244                   907 
#> linked_never_recorded 
#>                    35
```

## 2. The measurement and the state

[`dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
describes how the records arise. The count families take one row per
dyad and occasion.

| Family | Record on an occasion, given \\w \> 0\\ | Given \\w = 0\\ |
|----|----|----|
| `"poisson"` | Poisson count with mean \\w \varepsilon\\ | Poisson with mean \\q \varepsilon\\ |
| `"negbin"` | negative binomial count with mean \\w \varepsilon\\ and shape \\\phi\\ | Poisson with mean \\q \varepsilon\\ |
| `"detection"` | recorded with probability \\1 - e^{-w \varepsilon}\\ | recorded with probability \\q\\ |
| `"table"` | any log-likelihood, given for \\w = 0, 1, \dots\\ | the first value |

`"erased"` and `"binary"` reproduce
[`latent_multigraph_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
and
[`llr_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).
Dyads that are not listed carry no data, unless `default_exposure` says
that they were looked for and never recorded.

``` r

m <- dyad_measurement("negbin", dy[rows, ], count = n, exposure = eps, occasion = occ,
                      shape = phi_true, fp_rate = q_true)
st <- latent_poisson_block_state(g, m, type = "type")
```

## 3. Reconstruction

[`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
alternates sweeps of the weights with sweeps of the partition. Half of
the weight updates are heat-bath draws from the exact conditional
distribution of a weight (`heat_bath = 0.5`), which reach large weights
in one step, and the rest change a weight by one.
[`multiplicity_marginals()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
returns the posterior probability of a link and the mean and standard
deviation of the weight of every listed dyad, in the order of `m$dyads`.

``` r

rec <- reconstruct_network(st, nsamples = 150L, burnin = 150L)
mm <- multiplicity_marginals(rec)
head(mm)
#>   from to p_edge   mean_w     sd_w
#> 1    1 25      1 4.706667 2.034852
#> 2    2 25      1 5.326667 1.520950
#> 3    3 25      1 2.480000 1.273944
#> 4    4 25      1 4.826667 1.499985
#> 5    5 25      1 3.813333 1.845306
#> 6    6 25      1 2.840000 1.316966
```

The block model lets a dyad borrow from the dyads of the same groups.
The posterior separates links from non-links better than whether the
dyad was ever recorded, and its mean weight is closer to the truth than
the raw rate, events over exposure.

``` r

rmse <- function(x) sqrt(mean((x - w)^2))
c(auc_posterior = evaluate_edge_prediction(mm$p_edge, as.integer(w > 0))$roc_auc,
  auc_recorded = evaluate_edge_prediction(as.numeric(N > 0), as.integer(w > 0))$roc_auc,
  rmse_posterior = rmse(mm$mean_w), rmse_raw_rate = rmse(N / E))
#>  auc_posterior   auc_recorded rmse_posterior  rmse_raw_rate 
#>      0.9817253      0.8988669      0.6645387      0.9839123
```

The posterior mean pulls the largest weights towards the mean of their
groups, which is the price of the smaller error overall. A linked dyad
that was never recorded keeps a much higher probability of a link than
an unlinked one with the same empty record.

``` r

c(linked = mean(mm$p_edge[w > 0 & N == 0]), unlinked = mean(mm$p_edge[w == 0 & N == 0]))
#>     linked   unlinked 
#> 0.42095238 0.04075893
```

``` r

op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
lim <- c(0, max(w, N / E))
jit <- w + runif(length(w), -0.2, 0.2)
plot(jit, N / E, xlim = range(jit), ylim = lim, pch = 16, cex = 0.5, col = "#00000055",
     xlab = "True weight", ylab = "Estimated weight", main = "Events / exposure")
abline(0, 1, col = "#C44E52")
plot(jit, mm$mean_w, xlim = range(jit), ylim = lim, pch = 16, cex = 0.5, col = "#00000055",
     xlab = "True weight", ylab = "Estimated weight", main = "Posterior mean")
abline(0, 1, col = "#C44E52")
```

![Two scatterplots of estimated against true weight. The raw rate
scatters widely around the diagonal, and the posterior mean lies closer
to it.](weighted-reconstruction_files/figure-html/figure-1.png)

``` r

par(op)
```

[`edge_multiplicity_probabilities()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
gives the exact conditional distribution of each weight given the
partition and the other weights of a state. Central 90% intervals from
it cover the true weight in at least 90% of the dyads, and in more
because the weights are integers.

``` r

pm <- edge_multiplicity_probabilities(rec$state, dy, w_max = 30L)
cdf <- t(apply(pm, 1L, cumsum))
lo <- apply(cdf, 1L, function(x) which(x >= 0.05)[1L] - 1L)
hi <- apply(cdf, 1L, function(x) which(x >= 0.95)[1L] - 1L)
mean(w >= lo & w <= hi)
#> [1] 0.9819444
```

## 4. Parameters of the measurement in an outer loop

The shape and the false-positive rate were taken as known above.
[`set_dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
replaces parameters or data of the measurement and keeps the latent
network and the partition, so that an outer loop can sample them. Here
Metropolis steps on the logarithm of the shape, under a flat prior,
alternate with sweeps of the network. Only the measurement part of the
description length changes with the shape.

``` r

st <- set_dyad_measurement(rec$state, shape = 6)   # start away from the truth
phi <- numeric(60L)
for (it in seq_along(phi)) {
  st <- reconstruct_network(st, nsamples = 1L, burnin = 1L, init_sbm = FALSE)$state
  ll <- -uncertain_description_length(st, sbm = FALSE)
  old <- st$measurement$args$shape
  new <- old * exp(rnorm(1L, 0, 0.25))
  st_new <- set_dyad_measurement(st, shape = new)
  ll_new <- -uncertain_description_length(st_new, sbm = FALSE)
  if (log(runif(1L)) < ll_new - ll + log(new) - log(old)) st <- st_new
  phi[it] <- st$measurement$args$shape
}
c(start = 6, posterior_median = median(phi[21:60]), true = phi_true)
#>            start posterior_median             true 
#>         6.000000         1.339745         1.500000
```

The same loop serves models in which the exposures depend on covariates
fitted elsewhere: recompute them and pass `exposure =`.

## References

Peixoto, T. P. (2018). Reconstructing networks with unknown and
heterogeneous errors. *Physical Review X* 8, 041011.

Peixoto, T. P. (2020). Latent Poisson models for networks with
heterogeneous density. *Physical Review E* 102, 012309.
