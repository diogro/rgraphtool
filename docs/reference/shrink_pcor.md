# Fast Shrinkage Partial Correlations

Schafer–Strimmer shrinkage partial correlations: the sample correlation
matrix is shrunk towards the identity, \\R^\* = (1 - \lambda) R +
\lambda I\\, and inverted. The inverse is computed through the Woodbury
identity in the \\M \times M\\ observation space, so for \\N \gg M\\ no
\\N \times N\\ matrix is formed unless requested: partial correlations
can be returned for selected pairs, or as the `top_k` strongest pairs,
streaming over blocks of variables.

## Usage

``` r
shrink_pcor(x, lambda = NULL, center = TRUE, pairs = NULL, top_k = NULL,
            matrix = NULL, nthreads = NULL)

shrink_pcor_lambda(x, center = TRUE)
```

## Arguments

- x:

  Numeric `N x M` matrix of variables (rows) by observations (columns),
  `M >= 3`. Rows must have non-zero variance.

- lambda:

  Shrinkage intensity in `[0, 1]`, or `NULL` (default) to estimate the
  Schafer–Strimmer optimal intensity from `x`. Fixing `lambda` keeps
  estimates from different data sets (for example two conditions of
  different size) on the same shrinkage scale.

- center:

  Logical; centre each variable (default `TRUE`). With `FALSE` the
  observations are taken to have known zero mean (for example regression
  residuals), correlations use \\\sum_k x\_{ik} x\_{jk}\\ without
  centring, and the intensity estimate uses the matching variance
  formula.

- pairs:

  Optional two-column integer matrix of 1-based variable pairs at which
  to return partial correlations.

- top_k:

  Optional number of strongest pairs (by absolute partial correlation,
  `i < j`) to return.

- matrix:

  Logical; return the full `N x N` matrix. Defaults to `TRUE` only when
  neither `pairs` nor `top_k` is given.

- nthreads:

  Number of threads for the `top_k` scan (`NULL` uses
  [`rgraphtool_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.md)).
  Results do not depend on the thread count.

## Value

`shrink_pcor_lambda()` returns the estimated intensity only (cost \\O(N
M^2)\\). `shrink_pcor()` returns a list with `lambda` (the intensity
used), `n_obs` (`M`), and as requested `matrix` (`N x N`, zero
diagonal), `pairs` (numeric vector aligned with `pairs`), and `top`
(data frame with `from`, `to`, `pcor`, sorted by decreasing
`abs(pcor)`).

## Details

With \\A\\ the standardized data scaled so that \\R = A A^\top\\, \\c =
\lambda / (1 - \lambda)\\ and the Cholesky factorization \\c I_M +
A^\top A = L^\top L\\, the partial correlations are \\\rho\_{ij} =
v_i^\top v_j\\ with \\u_i\\ the rows of \\A L^{-1}\\ and \\v_i = u_i /
\sqrt{1 - \|u_i\|^2}\\. Time is \\O(N M^2)\\ for the intensity and
factorization plus \\O(N^2 M)\\ for `top_k` or the full matrix; memory
is \\O(N M + M^2)\\ plus the requested output. With `lambda = 0` the
correlation matrix is inverted directly and must be non-singular.
Results match
[`corpcor::pcor.shrink()`](https://rdrr.io/pkg/corpcor/man/pcor.shrink.html)
for `center = TRUE`.

## References

Schafer, J. and Strimmer, K. (2005). A shrinkage approach to large-scale
covariance matrix estimation and implications for functional genomics.
*Statistical Applications in Genetics and Molecular Biology* 4(1):32.

## See also

[`shrinkage_covariance`](https://diogro.github.io/rgraphtool/reference/shrinkage_covariance.md)

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(50 * 20), nrow = 50, ncol = 20)
pc <- shrink_pcor(x)
pc$lambda
#> [1] 0.9109117
top <- shrink_pcor(x, top_k = 5)$top
top
#>   from to        pcor
#> 1   33 46  0.05575097
#> 2   22 48  0.05402035
#> 3   20 30 -0.04997324
#> 4   16 41  0.04726911
#> 5   30 47  0.04631879
```
