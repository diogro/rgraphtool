# Assortative & Ordered (Ranked) Communities

This article combines the `assortative_sbm` and `ordered_sbm` demos,
covering two specialized microcanonical SBM priors: the
**planted-partition SBM** for assortative community detection (Zhang &
Peixoto 2020) and the **ranked (ordered) SBM** for discovering directed
feed-forward hierarchies (Peixoto 2022).

## 1. Assortative community structure (planted-partition SBM)

The planted-partition model restricts block interactions to within-group
vs. between-group densities, yielding a sharper prior whenever community
structure is predominantly assortative.
[`compare_assortative_models()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
tests non-uniform and uniform planted-partition models directly against
general flat and nested SBMs.

``` r

lesmis <- load_or_fallback_lesmis()
g_lm <- lesmis$graph

set.seed(42)
pp_nu <- minimize_pp_blockmodel_dl(g_lm, uniform = FALSE)
pp_u  <- minimize_pp_blockmodel_dl(g_lm, uniform = TRUE)
print(pp_nu)
#> <planted-partition block state: degree-corrected, non-uniform assortativity, B = 5 (Be = 4.60), E_in/E = 76.8%, DL = 719.4225 nats>
pp_assortativity(pp_nu)
#> $E_in
#> [1] 195
#> 
#> $E_out
#> [1] 59
#> 
#> $E_total
#> [1] 254
#> 
#> $fraction_in
#> [1] 0.7677165
#> 
#> $B
#> [1] 5
#> 
#> $Be
#> [1] 4.598904
#> 
#> $err
#> [1] 43 32 29 16 75

set.seed(42)
cmp_pp <- compare_assortative_models(
  g_lm,
  models = c("pp", "pp_uniform", "sbm_flat", "sbm_nested"),
  method = "posterior",
  nsamples = 80L,
  thin = 5L,
  burnin = 40L
)
print(cmp_pp)
#> <assortative vs. general SBM comparison (DC, posterior/variational)>
#>       model B description_length posterior_entropy neg_log_evidence  delta
#>    sbm_flat 6            704.288            33.394          683.238  0.000
#>  sbm_nested 6            702.222            33.339          685.463  2.225
#>          pp 5            719.422            30.616          704.172 20.934
#>  pp_uniform 4            719.417            17.608          712.076 28.838
#>  posterior_weight
#>          9.02e-01
#>          9.75e-02
#>          7.31e-10
#>          2.70e-13
#> Best model: sbm_flat

set.seed(42)
post_pp <- sample_posterior(pp_nu, nsamples = 80L, thin = 5L, burnin = 40L)
mode_pp <- partition_mode_state(post_pp$samples)

old_par <- graphics::par(mfrow = c(1L, 2L), mar = c(7, 4, 3, 1))
tab <- cmp_pp$summary
graphics::barplot(
  tab$delta,
  names.arg = tab$model,
  las = 2,
  ylab = "Delta(-log P(A)) [nats]",
  col = ifelse(tab$model == cmp_pp$best_model, "darkorange", "steelblue"),
  main = "Assortative vs. general SBM (0 = best)"
)
graphics::par(mar = c(2, 2, 3, 1))
plot_marginals(
  g_lm, mode_pp,
  main = sprintf("Planted-partition marginals (B = %d)", pp_nu$B)
)
```

![](assortative-and-ordered-sbms_files/figure-html/assortative-sbm-1.png)

``` r

graphics::par(old_par)
```

## 2. Ordered (ranked) communities in directed networks

For directed networks with directional flow (such as neural circuits,
food webs, or citation hierarchies),
[`ranked_block_state()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md)
and
[`nested_ranked_block_state()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md)
jointly infer group memberships and a latent rank ordering \\u_r\\
separating upstream (\\u_i \< u_j\\), lateral (\\u_i = u_j\\), and
downstream (\\u_i \> u_j\\) edges.

``` r

celegans <- load_or_fallback_celegans()
g_ce <- celegans$graph

set.seed(42)
cmp_ord <- compare_ordered_models(
  g_ce,
  models = c("unordered_flat", "unordered_nested",
             "ranked_flat", "ranked_nested"),
  method = "map",
  nruns = 2L
)
print(cmp_ord)
#> <ordered (ranked) vs. unordered SBM comparison (DC, MAP)>
#>             model  B description_length   delta posterior_weight
#>  unordered_nested 18           8574.948   0.000         1.00e+00
#>     ranked_nested 13           8637.489  62.540         6.91e-28
#>       ranked_flat 15           8647.665  72.716         2.63e-32
#>    unordered_flat 14           8723.277 148.328         3.82e-65
#> Best model: unordered_nested

rk_nest <- cmp_ord$states$ranked_nested
ec <- ranked_edge_counts(rk_nest)
ec_tot <- ec$upstream + ec$lateral + ec$downstream
cat(sprintf(
  "Nested ranked SBM flow: %d upstream (%.1f%%), %d lateral (%.1f%%), %d downstream (%.1f%%)\n",
  ec$upstream, 100 * ec$upstream / ec_tot,
  ec$lateral, 100 * ec$lateral / ec_tot,
  ec$downstream, 100 * ec$downstream / ec_tot
))
#> Nested ranked SBM flow: 1207 upstream (51.2%), 994 lateral (42.1%), 158 downstream (6.7%)

old_par <- graphics::par(mfrow = c(1L, 2L), mar = c(8, 4, 3, 1))
tab_o <- cmp_ord$summary
graphics::barplot(
  tab_o$delta,
  names.arg = tab_o$model,
  las = 2,
  ylab = "Delta(DL) [nats]",
  col = ifelse(tab_o$model == cmp_ord$best_model, "darkorange", "steelblue"),
  main = "Unordered vs. ordered SBM (0 = best)"
)
graphics::par(mar = c(1, 1, 3, 1))
plot_ranked_hierarchy(
  rk_nest,
  vertex_cex = 0.65,
  main = "C. elegans ordered community hierarchy"
)
```

![](assortative-and-ordered-sbms_files/figure-html/ordered-sbm-1.png)

``` r

graphics::par(old_par)
```
