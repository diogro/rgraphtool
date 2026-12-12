# Maximum-overlap centre of a set of partitions

Finds a partition with the largest total overlap with a set of
partitions, and the fraction of item labels that disagree with it. These
are the R counterparts of graph-tool 4.2's `partition_overlap_center()`
and `nested_partition_overlap_center()`.

## Usage

``` r
partition_overlap_center(partitions, init = NULL, return_partitions = FALSE)
nested_partition_overlap_center(partitions, init = NULL,
  return_partitions = FALSE)
```

## Arguments

- partitions:

  A list of partitions of the same items. For
  `partition_overlap_center()`, integer label vectors (1-based) of equal
  length, with `NA` for an item absent from a partition. For
  `nested_partition_overlap_center()`, each partition is a list of label
  vectors, one per level, where level \\l + 1\\ labels the groups of
  level \\l\\.

- init:

  Optional initial centre, in the format of one partition. By default
  all items start in one group.

- return_partitions:

  If `TRUE`, also return the partitions relabelled to match the centre.

## Details

The centre \\\hat b\\ of the partitions \\b^{(1)}, \dots, b^{(M)}\\
solves the double maximization \$\$\hat b_i =
\mathop{\mathrm{argmax}}\_r \sum_m \delta\_{\mu_m(b^{(m)}\_i), r},
\qquad \mu_m = \mathop{\mathrm{argmax}}\_\mu \sum_r m^{(m)}\_{r,
\mu(r)},\$\$ where \\\mu_m\\ is a one-to-one relabelling of the groups
of partition \\m\\ and \\m^{(m)}\_{rs}\\ is its contingency table with
the centre. The two steps are iterated until the centre stops changing:
every partition is aligned with the centre (as
[`align_partition_labels`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md)
does), and every item takes its most common label. The result is a local
optimum that can depend on `init`.

The uncertainty is \$\$r = 1 - \frac{1}{NM}\sum_i\sum_m
\delta\_{\mu_m(b^{(m)}\_i), \hat b_i},\$\$ the mean fraction of the
partitions that disagree with the centre on an item. Absent items are
left out of the counts. For nested partitions the same is done at every
level, and the levels are combined with weights \\N_l - 1\\, where
\\N_l\\ is the number of items (groups of the level below) at level
\\l\\.

The group labels of the centre are arbitrary, and need not be those that
graph-tool returns for the same partitions: compare centres as
partitions, for instance with
[`rand_index`](https://diogro.github.io/rgraphtool/reference/variation_information.md).

## Value

A list with `center` (an integer label vector, or a list of them for
nested partitions), `uncertainty` (a number in \\\[0, 1\]\\) and, if
`return_partitions = TRUE`, `partitions` (the relabelled partitions).

## References

Peixoto, T. P. (2021). Revealing consensus and dissensus between network
partitions. *Physical Review X* 11, 021003.
doi:10.1103/PhysRevX.11.021003

## See also

[`partition_overlap`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md),
[`partition_mode_state`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md)
for a model-based consensus with per-item marginals,
[`variation_information`](https://diogro.github.io/rgraphtool/reference/variation_information.md)

## Examples

``` r
set.seed(1)
x <- c(6, 6, 3, 1, 2, 1, 2, 1, 1, 1, 1)
bs <- lapply(1:100, function(m) {
  y <- x
  y[sample(length(y), 1)] <- sample(5, 1)   # one item moved
  sample(6)[y]                              # labels shuffled
})
res <- partition_overlap_center(bs)
res$uncertainty
#> [1] 0.07272727
align_partition_labels(res$center, x)
#>  [1] 6 6 3 1 2 1 2 1 1 1 1

# nested partitions: items in 4 groups, and the groups in 2
nx <- list(rep(1:4, each = 5), c(1, 1, 2, 2))
nbs <- lapply(1:50, function(m) {
  y <- nx
  y[[1]][sample(20, 1)] <- sample(4, 1)
  y
})
nres <- nested_partition_overlap_center(nbs)
nres$center
#> [[1]]
#>  [1] 1 1 1 1 1 2 2 2 2 2 3 3 3 3 3 4 4 4 4 4
#> 
#> [[2]]
#> [1] 1 1 2 2
#> 
nres$uncertainty
#> [1] 0.02936364
```
