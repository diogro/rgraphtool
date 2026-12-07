# Prior for the number of edges of a latent network

Chooses the prior \\P(E)\\ for the number of edges \\E\\ of the latent
network of a reconstruction state. Its negative logarithm is added to
the description length.

## Usage

``` r
set_edge_count_prior(state, edge_count_dl = "none", aE = 1,
  connectance = c(1, 1))
```

## Arguments

- state:

  A reconstruction state: one made by
  [`measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`mixed_measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`uncertain_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`llr_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`latent_multigraph_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`latent_poisson_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  or one of the dynamics block states (for example
  [`pseudo_ising_block_state()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)).

- edge_count_dl:

  The prior, one of `"none"`, `"uniform"`, `"zipf"`, `"log-star"`,
  `"poisson"`, `"geometric"` and `"beta-binomial"` (see Details). `NULL`
  restores the default of the state.

- aE:

  Mean number of edges of the `"poisson"` prior.

- connectance:

  The two shapes `c(a, b)` of the Beta prior of the connectance, for
  `"beta-binomial"`. The prior mean of the connectance is `a / (a + b)`.

## Value

The state with the prior stored. Description lengths, edge probabilities
and the samplers
([`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
[`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md))
that are given this state use the prior.

## Details

The block model takes the number of edges as given. This does not matter
for an observed network, where \\E\\ is fixed, but the edges of a latent
network change during sampling. Without a prior (`"none"`), every number
of edges is equally likely beforehand, which is not a proper
distribution for multigraphs.

The states made by the uncertain-network constructors have no prior by
default, and the dynamics states use `"geometric"`. Both are the
defaults of graph-tool 3.9. graph-tool 4.2 uses `"uniform"` for simple
graphs and `"zipf"` for multigraphs by default.

With \\T\\ the number of vertex pairs that can hold an edge, the priors
are:

- `"uniform"`:

  \\P(E) = 1 / (T + 1)\\ for \\E \le T\\. It adds a constant to the
  description length and does not change the sampling. For simple
  graphs.

- `"zipf"`:

  \\P(E) = 1 / ((E + 1)(E + 2))\\. One more edge costs about \\2 / E\\.

- `"log-star"`:

  Rissanen's universal code for the integer \\E + 1\\.

- `"poisson"`:

  A Poisson distribution with mean `aE`.

- `"geometric"`:

  \\P(E) = (T / (T + 1))^E / (T + 1)\\.

- `"beta-binomial"`:

  The connectance \\E / T\\ has a Beta(`a`, `b`) prior, integrated out.
  With `c(1, 1)` it equals `"uniform"`. For simple graphs: more than
  \\T\\ edges have probability zero.

The first five are the options of graph-tool 4.2's entropy argument
`edge_count_dl`, and `"beta-binomial"` is an addition. For a bipartite
state \\T\\ counts the pairs of vertices of different types, where
graph-tool counts all pairs. For multigraphs \\E\\ is the sum of the
edge multiplicities.

`density = TRUE` in
[`uncertain_description_length()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
and
[`dynamics_description_length()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
is the older way to ask for the Poisson prior for one evaluation, and
takes precedence over the stored prior.

## Examples

``` r
g <- graph_create(6L, directed = FALSE)
graph_add_edges(g, rbind(c(1, 2), c(2, 3), c(1, 3), c(4, 5), c(5, 6)))
st <- uncertain_block_state(g, q = rep(0.9, 5), q_default = 0.05, nested = FALSE)
uncertain_description_length(st)
#> [1] 3.625777

st_z <- set_edge_count_prior(st, "zipf")
# five edges: the prior adds log(6) + log(7)
uncertain_description_length(st_z) - uncertain_description_length(st)
#> [1] 3.73767

# a wide prior for the connectance, centred at 20 percent
st_c <- set_edge_count_prior(st, "beta-binomial", connectance = c(1, 4))
```
