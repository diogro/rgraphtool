# Weighted & Layered Stochastic Block Models

This article combines the `weighted_sbm` and `layered_sbm` demos,
showing how to incorporate edge weights (discrete or continuous
covariates) and discrete multiplex layers into flat and nested SBMs.

## 1. Weighted / edge-covariate SBMs

`rgraphtool` implements all five Peixoto (2018) discrete and continuous
covariate distributions (`discrete-geometric`, `discrete-poisson`,
`discrete-binomial`, `real-exponential`, `real-normal`), including
simultaneous multi-covariate models and exact change-of-variables
log-Jacobians via
[`transform_weights()`](https://diogro.github.io/rgraphtool/reference/graph.md)
for comparing raw vs. log-transformed continuous models.

``` r

lesmis <- load_or_fallback_lesmis_weighted()
g <- lesmis$graph

w <- graph_edge_property(g, "value")
summary(w)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   1.000   1.000   2.000   3.228   4.000  31.000

# Discrete count covariate models (MAP description length)
set.seed(42)
cmp_disc <- compare_weight_models(
  g,
  weights = "value",
  nested = TRUE,
  method = "map",
  nruns = 3L
)
print(cmp_disc)
#> <weighted SBM model comparison (nested, DC, MAP)>
#>               model  B description_length jacobian_adj  delta posterior_weight
#>    discrete-poisson 11           1234.062            0  0.000         9.00e-01
#>   discrete-binomial 11           1236.260            0  2.197         1.00e-01
#>  discrete-geometric  6           1294.041            0 59.978         8.05e-27
#> Best weight model: discrete-poisson

# Continuous and log-transformed weight models with exact Jacobian adjustment
set.seed(42)
cmp_cont <- compare_weight_models(
  g,
  weights = "value",
  candidates = c("real-exponential", "real-normal", "log-normal"),
  nested = TRUE,
  method = "posterior",
  nsamples = 80L,
  thin = 5L,
  burnin = 40L
)
print(cmp_cont)
#> <weighted SBM model comparison (nested, DC, posterior/variational)>
#>             model B description_length jacobian_adj posterior_entropy
#>        log-normal 7           1147.174      205.164            25.391
#>       real-normal 6           1216.891        0.000            17.935
#>  real-exponential 5           1257.086        0.000            18.516
#>  neg_log_evidence   delta posterior_weight
#>          1130.037   0.000         1.00e+00
#>          1194.289  64.252         1.25e-28
#>          1243.866 113.829         3.67e-50
#> Best weight model: log-normal

best_w <- cmp_disc$best_state
set.seed(42)
unw <- minimize_nested_blockmodel_dl(g)
ov_w <- partition_overlap(nested_levels(best_w)[[1L]], nested_levels(unw)[[1L]],
                          norm = TRUE)
cat(sprintf("Level-0 partition overlap (weighted %s vs unweighted): %.3f\n",
            cmp_disc$best_model, ov_w))
#> Level-0 partition overlap (weighted discrete-poisson vs unweighted): 0.701

old_par <- graphics::par(mfrow = c(1L, 2L), mar = c(7, 4, 3, 1))
tab <- cmp_cont$summary
graphics::barplot(
  tab$delta,
  names.arg = tab$model,
  las = 2,
  ylab = "Delta(-log P(A, w)) [nats]",
  col = ifelse(tab$model == cmp_cont$best_model, "darkorange", "steelblue"),
  main = "Continuous weight models (0 = best)"
)
graphics::par(mar = c(2, 2, 3, 1))
plot_hierarchy(best_w,
               main = sprintf("Weighted nested SBM (%s)", cmp_disc$best_model))
```

![](weighted-and-layered-sbms_files/figure-html/weighted-sbm-1.png)

``` r

graphics::par(old_par)
```

## 2. Layered (multiplex) SBMs

When discrete edge types stratify a network into layers,
[`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)
compares the **edge-covariate** hypothesis (`independent = FALSE`, where
layers are edge labels on a shared topology) against the **conditionally
independent layers** hypothesis (`independent = TRUE`, where each layer
is generated independently given the shared vertex partition).

``` r

cat(sprintf("N = %d vertices, E = %d edges, C = %d discrete layers\n",
            graph_num_vertices(g), graph_num_edges(g), length(unique(w))))
#> N = 77 vertices, E = 254 edges, C = 17 discrete layers

set.seed(42)
cmp_l_map <- compare_layered_models(
  g,
  layers = "value",
  models = c("edge_covariates_dc", "edge_covariates_ndc",
             "independent_layers_dc", "independent_layers_ndc"),
  nested = TRUE,
  method = "map",
  nruns = 3L
)
print(cmp_l_map)
#> <layered SBM model comparison (nested, 17 layers, MAP)>
#>                   model B description_length   delta posterior_weight
#>     edge_covariates_ndc 7           1191.433   0.000         1.00e+00
#>      edge_covariates_dc 4           1211.407  19.974         2.12e-09
#>   independent_layers_dc 2           1480.218 288.785        3.82e-126
#>  independent_layers_ndc 3           1491.546 300.113        4.60e-131
#> Best layered model: edge_covariates_ndc

set.seed(42)
cmp_l_post <- compare_layered_models(
  g,
  layers = "value",
  models = c("edge_covariates", "independent_layers"),
  nested = TRUE,
  method = "posterior",
  nsamples = 80L,
  thin = 5L,
  burnin = 40L
)
print(cmp_l_post)
#> <layered SBM model comparison (nested, 17 layers, posterior/variational)>
#>               model B description_length posterior_entropy neg_log_evidence
#>     edge_covariates 4           1211.407            32.101         1193.358
#>  independent_layers 2           1486.479            34.587         1463.221
#>    delta posterior_weight
#>    0.000         1.00e+00
#>  269.863        6.31e-118
#> Best layered model: edge_covariates

best_l <- cmp_l_post$best_state
old_par <- graphics::par(mfrow = c(1L, 2L), mar = c(9, 4, 3, 1))
tab_l <- cmp_l_map$summary
graphics::barplot(
  tab_l$delta,
  names.arg = tab_l$model,
  las = 2,
  ylab = "Delta(DL) [nats]",
  col = ifelse(tab_l$model == cmp_l_map$best_model, "darkorange", "steelblue"),
  main = "Layered model variants (0 = best)"
)
graphics::par(mar = c(2, 2, 3, 1))
plot_hierarchy(best_l,
               main = sprintf("Layered SBM (%s)", cmp_l_post$best_model))
```

![](weighted-and-layered-sbms_files/figure-html/layered-sbm-1.png)

``` r

graphics::par(old_par)
```
