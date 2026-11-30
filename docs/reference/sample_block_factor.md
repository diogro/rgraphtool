# Nested block-factor model: posterior sampling

Posterior sampling of a nested block-factor model, a Gaussian model of
the rows of `Z`. Items share latent block factors, and block factors
share factors at higher levels. Item \\j\\ is \\\lambda_j\\ times its
block's factor plus noise; each factor is \\a\\ times its parent's
factor plus noise; roots are independent. Everything is on the
correlation scale, so items \\i\\ and \\j\\ correlate by \\\lambda_i
\lambda_j \Theta\[b_i, b_j\]\\, where \\\Theta\\ is itself a
block-factor model of the factors one level up. Anti-correlated items or
blocks share a factor through loadings of opposite sign, so the model is
not limited to assortative structure.

Nothing is thresholded or fitted:

- loadings are uniform on a grid in (-1, 1), or in (0, 1) for items with
  `positive = TRUE`, and are sampled with the partition;

- partitions take the nonparametric partition prior at every level, so
  the number of blocks is sampled.

An item in a singleton block shares no factor with any other item: on
pure noise every item stays a singleton. That answer, "no shared
factor", is distinct from one block, which means one general factor.

## Usage

``` r
sample_block_factor(Z, init = NULL, levels = 3L, grid = 50L, positive = FALSE,
                    sweeps = 200L, burnin = 100L, thin = 5L, merge_split = NULL,
                    chains = 1L, cores = NULL, verbose = FALSE, layers = NULL,
                    spike = 0)

block_factor_labels(x, level = 1L, chain = 1L, sample = NULL)

block_factor_robustness(x, level = 1L, min_size = 5L,
                        sample = c("consensus", "last"))

# S3 method for class 'block_factor_posterior'
print(x, ...)
```

## Arguments

- Z:

  Numeric matrix, items x coordinates: residuals in an orthonormal basis
  of the residual space (for expression data, genes x residual df). Rows
  are rescaled to \\\|\|z\|\|^2\\ = `ncol(Z)`.

- init:

  Optional initial partition of the rows (positive integer labels).
  Default: every item its own block.

- levels:

  Number of levels above the items.

- grid:

  Number of grid points for loadings.

- positive:

  If `TRUE`, item loadings are positive, so anti-correlated items fall
  in different blocks. Higher-level loadings keep a free sign.

- sweeps, burnin, thin:

  Sweeps kept after `burnin`; every `thin`-th is stored.

- merge_split:

  Merge, split and reshuffle proposals per sweep: one number for every
  level, or two, for the items and for each level above them (default
  `c(max(20, N / 5), 20)`).

- chains:

  Independent chains, each started from `init`.

- cores:

  Forked workers for the chains; see `parallel_starts`.

- verbose:

  Print progress every 10 sweeps.

- layers:

  Optional vector with one value per column of `Z`, assigning the
  coordinates to layers (conditions). All layers share the blocks and
  the tree above them, and every loading is one per layer, so an item
  can follow its block's factor in one layer and not in another. Rows
  are then rescaled within each layer. Default: one layer.

- spike:

  With `layers`: whether an item's loading in a layer can be exactly
  zero. Loadings that are not zero are uniform on the grid.

  - `0` (default): never.

  - `"count"`: for each block and layer, the number of items with a
    non-zero loading is uniform on `0..n`, and which items those are is
    uniform given the number. A block in which all or none of the items
    are active in a layer is cheap, and one in which half are is
    expensive. An item can be zero in every layer; it is then
    independent of its block.

  - a number in (0, 1): every loading is zero with that fixed prior
    probability, though not in every layer. With this form, two
    unrelated blocks that are each active in a different layer cost
    nothing to merge, and they do merge.

  Loadings of blocks on higher-level factors are always uniform. Ignored
  with one layer.

- x:

  A `block_factor_posterior`.

- level:

  Level, with 1 for blocks of items.

- chain:

  Chain index. With `sample = "consensus"` it may be several chains, or
  `"all"`: the consensus is then taken over the kept samples of those
  chains together.

- sample:

  In `block_factor_labels`: a sample index within the chain (default:
  the last), or `"consensus"` for the consensus partition, the maximum
  marginal labels after aligning the samples (see
  `partition_mode_state`). Chains of this model rarely visit each
  other's partitions, so the consensus pooled over chains is more
  reproducible than that of any one chain. In `block_factor_robustness`:
  `"consensus"` (default) or `"last"`, the partition that represents
  each chain.

- min_size:

  Smallest module reported.

- ...:

  Ignored.

## Details

The sampler is a partially collapsed Gibbs sweep:

1.  draw every latent factor top-down from its full conditional;

2.  at each level, move items between groups, with that level's factors
    integrated out and the parent factors fixed. Each move draws the
    group and the item's loading jointly.

At every level, three further moves act on a pair of items and are
accepted with the exact Metropolis-Hastings ratio. They reallocate items
by sequential allocation and propose new loadings with the allocation.

- Split: two items of one group anchor its two parts. The new part
  becomes a root or a child of any group of the level above, drawn in
  proportion to its marginal likelihood there.

- Merge: the group of the second item joins the group of the first,
  whatever its parent.

- Reshuffle: the items of the two groups are reallocated between them;
  each group keeps its parent.

The first item is drawn uniformly. At the items, the second is one of
the 20 items most correlated with it half of the time, and any other
item otherwise; above the items it is any other item. The choice does
not depend on the state, so it cancels in the acceptance ratio. Two
items of the same group give a split; of different groups, a merge or a
reshuffle with equal probability. A group with a parent keeps at least
two items, a parent keeps at least two children, and above the items
both parts of a split need two children.

Structure rules:

- level-1 groups may be singletons, and singleton groups are roots;

- groups above level 1 have at least two children. They form by pair
  moves, and a two-child root group dissolves when a child leaves.

Given the tree every factor is isotropic Gaussian, so a node holds one
precision and one vector. Memory is O((N + B) df) and a sweep costs O(N
B df); no N x N or B x B matrix is formed.

Chains of this model rarely visit each other's modes. Robustness is
therefore measured between independent chains: in
`block_factor_robustness`, for each module of a chain's partition (its
consensus over kept samples by default), it is the mean best Jaccard
index with a module of each other chain. Agreement between chains cannot
tell discrete modules from a continuum that every chain cuts the same
way.

## Value

`sample_block_factor` returns a `block_factor_posterior`: `chains`
holds, per chain, `samples` (integer matrices N x `levels` of ancestor
codes, `id + 1e6 * (level - 1)`, giving the item's ancestor at that
level or the root it stops at below it), `trace` (groups and roots per
level, items sharing a factor, accepted splits, merges and reshuffles
per sweep), `log_prob` (per sweep, `log_lik`, the log likelihood of the
tree and loadings with every factor integrated out, up to the constant
\\-N df \log(2 \pi) / 2\\, and `log_prior`; their sum is the log
posterior up to a constant, and chains that have converged to the same
distribution fluctuate around the same value), and the final `blocks`,
`loadings` and `levels`; `sample_loadings` holds the item loadings of
every kept sweep (items x layers), which
[`block_factor_loadings`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.md)
summarizes. With `layers`, `loadings` is a matrix with one column per
layer, the columns of `Z` are taken in layer order, and the object also
holds `layer_names` and `layer_sizes`.

`block_factor_labels` returns integer labels `1..B` per item.
`block_factor_robustness` returns a data frame with `chain`, `module`,
`size` and `robustness`.

## References

Dahl, D. B. (2003). An improved merge-split sampler for conjugate
Dirichlet process mixture models. Technical report 1086, University of
Wisconsin.

van Dyk, D. A. and Park, T. (2008). Partially collapsed Gibbs samplers.
Journal of the American Statistical Association 103, 790-796.

Peixoto, T. P. (2017). Nonparametric Bayesian inference of the
microcanonical stochastic block model. Physical Review E 95, 012317.

## Examples

``` r
set.seed(1)
d <- 100
f <- matrix(rnorm(3 * d), 3, d)
b <- rep(1:3, each = 20)
X <- 0.7 * f[b, ] + sqrt(1 - 0.49) * matrix(rnorm(60 * d), 60, d)
p <- sample_block_factor(X, sweeps = 20, burnin = 20, chains = 2)
p
#> Nested block-factor posterior: 0 items, df 100, 3 levels, 2 chains
#>   level 1: 3.0 groups (range 3-3)
#>   level 2: 0.2 groups (range 0-1)
#>   level 3: 0.0 groups (range 0-0)
#>   items sharing a factor: Inf%
table(block_factor_labels(p, 1), b)
#>    b
#>      1  2  3
#>   1 20  0  0
#>   2  0 20  0
#>   3  0  0 20
block_factor_robustness(p)
#>   chain module size robustness
#> 1     1      1   20          1
#> 2     1      2   20          1
#> 3     1      3   20          1
#> 4     2      1   20          1
#> 5     2      2   20          1
#> 6     2      3   20          1
```
