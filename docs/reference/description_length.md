# Common accessors for block states

`description_length()` is an S3 generic returning a state's description
length in nats; each method calls the family's own function
([`block_description_length()`](https://diogro.github.io/rgraphtool/reference/block_state.md),
[`nested_description_length()`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
[`weighted_description_length()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md),
[`layered_description_length()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
[`pp_description_length()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
[`dynamics_description_length()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md),
and so on). `state_blocks()` returns the vertex partition at a hierarchy
level for flat and nested states (and the SBM prior of dynamics states).
`is_nested_state()` tells flat and nested states apart, and
`is_block_state()` is `TRUE` for a state of any family, so code handling
several families needs no class checks of its own.

## Usage

``` r
description_length(state, ...)
state_blocks(state, level = 0L)
is_nested_state(state)
is_block_state(x)
```

## Arguments

- state:

  A block state of any family, e.g. from
  [`block_state`](https://diogro.github.io/rgraphtool/reference/block_state.md),
  [`nested_block_state`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
  [`weighted_block_state`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md),
  [`layered_block_state`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`pp_block_state`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
  or a minimizer.

- ...:

  Passed to the family's own description-length function (for example
  `degree_prior` or `lmemb`).

- level:

  Hierarchy level (0 = finest). Flat states have only level 0; dynamics
  states use the hierarchy of their SBM prior.

- x:

  Any object.

## Value

`description_length()`: a numeric scalar. `state_blocks()`: an integer
vector with one group label per vertex. `is_nested_state()`,
`is_block_state()`: a logical scalar.

## See also

[`block_membership`](https://diogro.github.io/rgraphtool/reference/block_state.md),
[`nested_project`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md)

## Examples

``` r
g <- graph_create(6, directed = FALSE)
graph_add_edges(g, rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6), c(4, 6)))
st <- block_state(g, c(1, 1, 1, 2, 2, 2))
description_length(st)
#> [1] 14.87817
state_blocks(st)
#> [1] 1 1 1 2 2 2
nst <- nested_block_state(g, list(c(1, 1, 1, 2, 2, 2), c(1, 1)))
description_length(nst)
#> [1] 15.57132
state_blocks(nst, level = 1)
#> [1] 1 1 1 1 1 1
is_nested_state(nst)
#> [1] TRUE
```
