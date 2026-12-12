# Changelog

## rgraphtool 0.10.0

- The bipartite minimizers
  ([`minimize_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  [`minimize_nested_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md))
  now search as graph-tool 4.2’s multilevel algorithm does: blocks are
  merged in levels that keep 90% of the blocks, the single-vertex sweeps
  after each level keep the number of blocks, every level is kept, and
  the number of blocks is found by bisection. The result is refined by
  merge steps in which no merge raises the description length. The
  earlier search halved the blocks at each level and let the sweeps
  create blocks. On deep count data (about 100,000 UMIs per cell) the
  sweeps re-created gene blocks as fast as the merges removed them, and
  a fit of 400 cells by 1,000 genes did not end. With row blocks fixed
  at two, 300 cells by 1,000 genes now take about 4 s (45 to 274 s
  before) and reach a lower description length in each of three runs,
  and 1,000 cells take about 18 s. Fits of the same data differ from
  those of 0.9.0.
- Bipartite MCMC
  ([`mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md)
  on a bipartite state) sampled the wrong distribution with
  `multiflip = TRUE`, the default. The merge and split moves left the
  probability of choosing a merge or a split out of the acceptance
  ratio, and took the reverse of a merge to choose among all blocks
  where the split chooses among blocks of two or more vertices. On a 3 x
  4 count matrix the total variation distance from the enumerated
  posterior was 0.28 (`edge_prior = "bipartite"`) and 0.08
  (`"unipartite"`), with too many blocks; it is now 0.014 and 0.005, the
  level of single-vertex moves alone. Samples drawn with
  `multiflip = TRUE` in earlier versions should be drawn again. The
  minimizers were not affected.
- The bipartite merge, split and merge-split moves now propose a split
  as graph-tool does: the vertices are placed at random or one by one,
  Gibbs sweeps between the two blocks follow (`gibbs_sweeps`, the first
  half at `beta = 1`), and the probability of the last sweep is the
  proposal probability, replayed for the reverse move. The earlier
  uniformly random split was almost never accepted for a block of more
  than about 20 vertices. On an 80 x 80 count matrix with four planted
  blocks per side, 200 sweeps from row blocks scattered over 10 blocks
  recover the planted rows (adjusted Rand index 1.00) where
  single-vertex moves reach 0.63.
- Bipartite MCMC at `beta = Inf` made 37% of the moves that lengthen the
  description (a rejected move was coded as log probability -1). It is
  now greedy.
- Nested ranked MCMC
  ([`mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md)
  on a nested ranked state) never created or removed a group at any
  level, and accepted every move that did not lengthen the description
  whatever its proposal probabilities. Samples kept the starting number
  of groups: on a 4-vertex graph the total variation distance from the
  enumerated posterior was 0.87 to 0.94. It is now 0.006 to 0.019 in the
  eight combinations of `distance`, `unique` and `degree_corrected`. The
  sweep uses the moves of the nested weighted sampler: with probability
  `d` a vertex splits off into a new group under the same parent, or a
  vertex alone in its group joins a group with the same parent. A new
  group draws its rank from the `M` ranks, or with `unique = TRUE` its
  place in the order. Samples drawn from nested ranked states in earlier
  versions should be drawn again.
- The rank of a lone group can now change in ranked MCMC (flat and
  nested) when ranks may repeat. It was fixed while there was one group.
- Nested layered MCMC sampled a biased distribution: a vertex alone in
  its block could move to a block under another parent, with the reverse
  taken to be the creation of a block, and the levels above level 0
  never changed their number of groups. With three levels on a 4-vertex
  graph the total variation distance from the enumerated posterior was
  0.095; it is now 0.017, the sampling noise. It uses the same moves as
  the nested weighted sampler. In both samplers the top level may split,
  as in the nested weighted sampler; add a level with one group to keep
  a fixed root above the levels of interest.
- Flat ranked MCMC sampled a biased distribution in every mode, with
  single-vertex moves alone too (total variation distance from the
  enumerated posterior 0.05 to 0.24 on a 4-vertex graph). A new group
  took whatever rank its slot last had instead of a proposed one, with
  `unique = TRUE` sometimes a rank already in use, and a merge took the
  reverse split to be uniform. The state is now the partition with the
  rank of every group: a new group draws its rank from the `M` ranks, or
  with `unique = TRUE` its place in the order, and merges and splits use
  graph-tool’s Gibbs split with a replayed reverse probability. The
  distance is now 0.006 to 0.011. The sweep at `beta = Inf`, which the
  minimizer uses, is unchanged. Samples drawn from ranked states in
  earlier versions should be drawn again.
- With `distance = TRUE` and `unique = TRUE` the order of the groups was
  lost each time a ranked state was handed back to R. The groups are now
  relabelled in rank order.
- Nested overlap states came back from
  [`overlap_mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md)
  and
  [`minimize_nested_overlap_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md)
  with a scrambled hierarchy: the upper levels listed the groups in
  order of first appearance among the half-edges, and the half-edge
  labels in another order, so every group got the parent of another
  whenever the two orders differed. The description length of the
  returned state then differed from the one reported.
- Nested overlap MCMC sampled a biased distribution (total variation
  distance 0.036 on a 3-vertex path; now 0.004): a new group took the
  parent its slot last had. It uses the split-off and absorb moves of
  the nested weighted sampler at every level.
- Nested weighted MCMC ignored `B_max`. It now bounds the groups of
  level 0.
- `psingle`, `psplit`, `pmerge`, `pmergesplit` and `gibbs_sweeps` are
  read by the unweighted flat and nested samplers only (the bipartite
  sampler reads `gibbs_sweeps`). Changing one for a weighted, layered,
  planted-partition, ranked or bipartite state now gives a warning
  instead of doing nothing silently.
- `control` of the bipartite minimizers: `r` is now the fraction of
  blocks kept per level (default 0.9; a value above 1 is read as
  `1 / r`), `merge_sweeps` replaces `n_cand`, and `mh_sweeps` is new. An
  unknown control is an error.
- [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  with `nsamples > 0` sampled networks with far too few edges. The
  description length gives a weight the probability of a grid cell of
  width `xdelta`, but the sampler drew weights from a continuous range,
  so each edge was short of a factor `xdelta` (about 18 nats at the
  default `1e-8`). On three vertices with a prior that puts 32% on at
  least one edge, 20,000 samples held none. Weights and node parameters
  now move in whole grid steps, and an added edge draws its weight from
  the grid cells of the proposal window. With a coarse grid the sampler
  matches enumeration (total variation 0.01). Posterior edge
  probabilities from earlier versions should be computed again. The
  greedy fit (`nsamples = 0`) was not affected.
- [`dynamics_description_length()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  had defaults of its own for `normal`, `mu`, `sigma`, `latent_edges`,
  `density`, `aE`, `xdist_uniform` and `tdist_uniform`, which replaced
  the settings stored in the state. The description length of a
  reconstruction’s state then differed from the one the reconstruction
  reported. These arguments now default to `NULL`, which keeps the
  state’s settings, as do `normal`, `mu` and `sigma` of
  [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md).
- [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  warns when `normal = TRUE` is given with `xdist = TRUE`, where it has
  no effect.
- The heat-bath update of a latent Poisson state left out the edge-count
  prior of
  [`set_edge_count_prior()`](https://diogro.github.io/rgraphtool/reference/set_edge_count_prior.md),
  so it and the Metropolis moves sampled different distributions (total
  variation 0.13 from enumeration with `heat_bath = 1`, 0.08 at the
  default 0.5; now 0.005). The same term was missing from
  [`edge_probabilities()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  and
  [`edge_multiplicity_probabilities()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  of such a state. States without an edge-count prior, the default, were
  not affected.
- A directed overlap state with `degree_corrected = TRUE`,
  `degree_prior = "distributed"` and `gen_overlap = FALSE` had two
  description lengths for one partition: a newly built state counted a
  vertex that is in a group only through its in-edges (or only its
  out-edges) apart from the vertices outside the group, and a state
  reached by moves did not. The sampler was biased by it (total
  variation 0.16 from enumeration, now 0.015). Such vertices are now
  always counted with the others of degree 0, so the description length
  of these states differs from 0.9.0.
- The nested ranked, layered and weighted samplers now propose merges,
  splits and merge-splits of groups at every level, as graph-tool’s
  nested states do: only groups with the same parent merge, and the two
  halves of a split keep the parent. Each level gets three attempts per
  sweep. `multiflip = FALSE` gives single-node moves only. Against exact
  enumeration of 2- and 3-level hierarchies (154 to 1,915 states, 60,000
  samples) the total variation distance is 0.002 to 0.029, the same as
  with single-node moves alone. From a one-group start on a 200-vertex
  graph with four planted groups the samplers recover the groups in 10
  to 45 sweeps. With single-node moves they stayed at one group for
  1,000 sweeps.
- These samplers no longer rebuild the hierarchy for every proposal. A
  move at level l costs the degree of the moved nodes plus the size of
  the block graphs above l. On a 2,000-vertex graph, 20 sweeps of
  single-node moves take 0.14 s (ranked), 0.17 s (layered) and 0.10 s
  (weighted), against 0.65 s, 1.94 s and 0.84 s before. With `d = 0.3`
  the times are 0.29 s, 0.36 s and 0.18 s against 5.0 s, 48 s and 20 s.
- The nested weighted sampler now uses `c * 2^l` at level l, like the
  other nested samplers and graph-tool, and all three accept a per-level
  vector for `c`. They sweep the levels from the bottom up and warn if
  `ls_shuffle = FALSE`. Results carry `multiflip_accepted`, the accepted
  splits, merges and merge-splits.
- A nested layered state whose level-0 labels were not in order of first
  appearance was read with its level-1 partition assigned to the wrong
  groups, so a hierarchy returned by
  [`mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md)
  could change when passed back in. Labels now keep their order.
- [`overlap_mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md)
  now also splits a group, merges two groups, or merges two and splits
  them again, after graph-tool’s merge-split algorithm, for flat and
  nested overlap states (`multiflip = TRUE`, the default, and
  `gibbs_sweeps`). Each sweep makes three such attempts per level,
  counted in `multiflip_attempts` and `multiflip_accepted`. On graphs of
  two or three edges the total variation distance from the enumerated
  posterior is 0.002 to 0.02 at 40,000 samples, as with single half-edge
  moves. On a graph of 36 vertices in three planted groups, each cut in
  two at the start, sweeps at `beta = Inf` reach the planted partition
  in 2 to 10 sweeps in 10 of 10 runs (description length 353.4 to
  311.8). Single moves do not in 100 sweeps. A sweep takes about 2 ms
  where it took 0.5 ms (130 edges). Chains with a fixed seed differ from
  those of 0.9.0.
- A group for a half-edge is now proposed as in graph-tool: through a
  half-edge drawn among those of its vertex and their opposite ends,
  where only the opposite end of the half-edge itself was used.
- [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  and
  [`infer_triadic_closure()`](https://diogro.github.io/rgraphtool/reference/latent_closure_block_state.md)
  end each partition sweep with three proposals to merge two groups,
  split one, or merge two and split them again (`merge_split = TRUE`),
  as graph-tool’s `multiflip_mcmc_sweep()` does: the split is built by
  Gibbs sweeps between the two groups and the merge partner is drawn
  through the edges. They sample the same posterior as the single-vertex
  moves (total variation 0.003 to 0.014 from the enumerated partition
  posterior at 60,000 samples, as without them). On a measured network
  of 200 vertices with four planted groups, a chain started from one
  group reaches an adjusted Rand index of 0.95 in 20 to 60 sweeps. With
  single-vertex moves it was still in one group after 3,000.
- New option `sbm_proposals` of
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  off by default. With `sbm_proposals = TRUE` the edge sweeps choose the
  dyad that gains an edge as graph-tool’s edge sampler does: a dyad that
  holds an edge, a uniformly random dyad, or a dyad drawn from the
  current block model. One step in five draws the new multiplicity from
  a geometric distribution, so it can change by more than one. It helps
  on sparse networks with many groups: on a planted network of 600
  vertices in 20 groups with 30% of the edges unobserved, 14.8% of the
  proposed new edges were accepted (6.1% with uniform dyads) and 588 of
  the 735 hidden edges were visited in 600 sweeps (466 without). On a
  dense network it only adds time, about 6% on a bipartite network of
  14,300 dyads with 96% of them linked. The posterior is the same (total
  variation 0.011 to 0.035 from the enumerated joint posterior, 0.014 to
  0.036 without).
- A latent Poisson state with a forbidden multiplicity between two
  allowed ones (a `"table"` measurement with `-Inf` at one edge and a
  finite value at two) is not sampled correctly with `heat_bath = 0`:
  steps of one edge cannot pass the forbidden value (total variation
  0.043). The geometric steps of `sbm_proposals = TRUE` pass it (0.004).
  The default heat bath is not affected.
- [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  with `nsamples > 0` has the moves of graph-tool’s sampler that it
  lacked. Under the histogram priors (`xdist`, `tdist`) a proposal for a
  weight or a node parameter takes, with probability `pold` (new
  argument, default 0.5), one of the values already in use. All the
  edges (nodes) of one value move together (graph-tool’s `xvals_sweep`,
  `tvals_sweep`). An edge can move to another dyad, or two edges
  exchange ends or weights, without being deleted first
  (`swap_mcmc_sweep`). New values are still random-walk steps on the
  grid, not draws from graph-tool’s bisection sampler. Before, two edges
  came to share a weight only by chance, one grid cell in
  `2 * w_step / xdelta`. On 30 vertices with 60 edges of equal weight,
  chains started from the greedy fit (45 distinct weights) and from the
  truth (1) stayed at 42 and 2 distinct weights over 2,000 sweeps. With
  `pold = 0.5` both move over the same range (9 to 60). A sweep takes
  about twice as long. On coarse grids the sampler matches enumeration
  at `pold` 0, 0.5 and 0.9, with the SBM, and for the exchange moves in
  undirected and directed graphs (total variation 0.005 to 0.05 over 729
  to 4,096 states at 40,000 samples, the level of independent draws).
  With `sbm = FALSE` and `xdist = TRUE` at the default `xdelta` the
  sampler now reaches networks with many more edges of a shared small
  weight and a lower description length, which the earlier sampler did
  not find.
- [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  with `nsamples > 0` also ends each sweep with three proposals to
  merge, split or merge and split groups of the SBM
  (`merge_split = TRUE`), the moves of
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md).
  With single-vertex moves the sampled partitions stayed where the chain
  started. On a pseudo-normal model of 100 variables, a chain started
  from a fit with two groups kept two groups in every one of 400 samples
  (4,000 sweeps) while three chains started from one group kept one, and
  the co-clustering probabilities of two chains differed by 0.40 on
  average. With the new moves the four chains agree (0.012 or less).
  Edge probabilities and mean weights agreed between chains before and
  after.
- New option `bisection` of
  [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md),
  off by default. With `bisection = TRUE`, sampling (`nsamples > 0`)
  also proposes new weights and node parameters from graph-tool’s
  bisection sampler, which approximates the conditional distribution of
  a value from the points evaluated while its minimum is located, and an
  added edge draws its weight from the same sampler instead of a uniform
  window. `pxu` and `ptu` (0.1, as in graph-tool) are then the
  probabilities that a proposed value already in use is drawn uniformly,
  and otherwise it is the one nearest to a draw from the sampler. It
  helps when the random walk seldom has a new value accepted (0.001 of
  the proposals on a 100-node pseudo-normal example, against 0.06 to
  0.07 from the sampler). A sweep costs 3.3 times more on that example
  and 5.6 times more on a 30-node pseudo-Ising one, and edge
  probabilities and partitions agree between chains without it. The
  sampled posterior is the same: on 14 enumerable models the total
  variation distance to the exact posterior stays at the level of
  independent samples. The default gives the same output as before for
  the same seed.
- [`minimize_ranked_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md)
  and
  [`minimize_nested_ranked_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md)
  are about 10 times faster and find shorter description lengths. On
  the C. elegans neural network (297 vertices) a fit takes 0.15 s
  instead of 1.5 s and the mean description length over 10 seeds falls
  from 8623.9 to 8587.3 nats (8656.9 to 8638.0 with degree correction).
  On the political blogs network (1490 vertices) a fit takes 1.2 s
  instead of 14 s, with means of 64021.7 against 64033.7 and, with
  degree correction, 61714.8 against 61906.4. The search is now
  graph-tool’s multilevel search, with the groups placed in the rank
  order after every level, followed by an annealing from its result.
  Single-vertex moves no longer allocate memory, and merging two groups
  costs the number of groups next to them, not their vertices. With
  `distance = TRUE` the gain is 5 to 6 times. Fits with a fixed seed
  differ from earlier versions.
- Both functions gain `control`, a list of search settings:
  `anneal_sweeps` (400; 0 returns the multilevel result, about 4 times
  faster), `beta_start`, `beta_end`, `quench_sweeps`, `starts` and the
  multilevel settings of
  [`minimize_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/minimize_blockmodel_dl.md).
- With `distance = TRUE` and `unique = TRUE` the ranked minimizers
  reported a description length that differed from
  [`description_length()`](https://diogro.github.io/rgraphtool/reference/description_length.md)
  of the returned state (by up to 28 nats on the C. elegans network).
  They now agree. The greedy sweeps could also give a new group a rank
  already in use when `unique = TRUE`.
- New functions compare two partitions of the same items:
  [`variation_information()`](https://diogro.github.io/rgraphtool/reference/variation_information.md),
  [`mutual_information()`](https://diogro.github.io/rgraphtool/reference/variation_information.md)
  (normalised or adjusted for chance),
  [`reduced_mutual_information()`](https://diogro.github.io/rgraphtool/reference/variation_information.md),
  [`rand_index()`](https://diogro.github.io/rgraphtool/reference/variation_information.md)
  (plain, or the adjusted Rand index with `adjusted = TRUE`) and
  [`split_join_distance()`](https://diogro.github.io/rgraphtool/reference/variation_information.md).
  They accept arbitrary integer, character or factor labels, use only
  the nonzero cells of the contingency table, and return the values of
  graph-tool 4.2.
  [`contingency_graph()`](https://diogro.github.io/rgraphtool/reference/variation_information.md)
  returns the contingency table as a bipartite graph.
  [`partition_overlap_center()`](https://diogro.github.io/rgraphtool/reference/partition_overlap_center.md)
  and
  [`nested_partition_overlap_center()`](https://diogro.github.io/rgraphtool/reference/partition_overlap_center.md)
  find the partition with the largest overlap with a set of partitions,
  and the fraction of labels that disagree with it.

## rgraphtool 0.9.0

- [`knn_graph()`](https://diogro.github.io/rgraphtool/reference/knn_graph.md)
  and
  [`knn_neighbors()`](https://diogro.github.io/rgraphtool/reference/knn_graph.md):
  exact k-nearest-neighbour search on the rows of a numeric matrix
  (Euclidean or cosine distance, multithreaded, ties broken by index),
  and the undirected union or mutual neighbour graph with the distances
  as edge property `"distance"`.
- [`bipartite_graph()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
  reads a sparse `Matrix` from its nonzero entries instead of making it
  dense, so large count matrices fit in memory. `Matrix` is now in
  Suggests.
- Edge multiplicities in the bipartite SBM: `eweight` in
  [`bipartite_block_state()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  [`nested_bipartite_block_state()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  their minimizers and
  [`compare_bipartite_models()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
  (an edge property name or a vector of non-negative integers). An edge
  of multiplicity `m` counts as `m` parallel edges, so description
  lengths, fits and MCMC equal those of the expanded multigraph, but the
  graph keeps one edge per nonzero entry.
  `bipartite_graph(weight_mode = "count")` stores counts as edge
  property `"count"`, which the minimizers use as `eweight`. On a
  simulated 1500 x 1000 count matrix (2.4 million UMIs) the graph has
  3.2 times fewer edges and the nested fit is about 20% faster than with
  `weight_mode = "multigraph"`.
  [`bipartite_edge_counts()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
  weights by multiplicity and no longer loops over edges in R. The
  integer lookup tables of the bipartite states are capped at 2^21
  entries, beyond which they call
  [`lgamma()`](https://rdrr.io/r/base/Special.html) and
  [`log()`](https://rdrr.io/r/base/Log.html).

## rgraphtool 0.8.1

- Compared with graph-tool 4.2 (`tools/reference/parity42/`) and ported
  its corrections. These description lengths change: the ranked SBM with
  `distance = TRUE`, the parallel-edge term of the overlapping SBM, the
  layer membership term of independent layers
  ([`layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md)
  and the layered planted-partition state), the hyperprior of nested
  `"real-normal"` weighted states, and the Poisson edge-count prior
  (`density = TRUE`) of the reconstruction states, whose sign was
  reversed. The remaining differences are listed in the README
  (“Differences from graph-tool 4.2”).
- [`set_edge_count_prior()`](https://diogro.github.io/rgraphtool/reference/set_edge_count_prior.md):
  a prior for the number of edges of the latent network of a
  reconstruction state (measured, mixed, uncertain, LLR, latent
  multigraph, latent Poisson and dynamics). The options are those of
  graph-tool 4.2’s `edge_count_dl` (`"uniform"`, `"zipf"`, `"log-star"`,
  `"poisson"`, `"geometric"`), checked against 4.2, and
  `"beta-binomial"`, a Beta prior on the connectance. The prior enters
  the description length, the edge probabilities and the samplers. The
  defaults do not change: no prior, and the geometric one for dynamics.
- [`label_biconnected_components()`](https://diogro.github.io/rgraphtool/reference/topology.md)
  put parallel edges in separate components and reported one of them as
  a bridge. Fixed.

## rgraphtool 0.8.0

- [`latent_poisson_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  and
  [`dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md):
  weighted latent networks (roadmap milestone 15, steps a and b). A
  latent multigraph with integer multiplicities under the exact
  multigraph SBM prior is observed through a per-dyad log-likelihood of
  the data given the multiplicity, so every change of multiplicity is
  scored and not only whether an edge exists. Three measurement families
  so far: `"erased"` (reproduces
  [`latent_multigraph_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)),
  `"binary"` (reproduces
  [`llr_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md))
  and `"table"` (the log-likelihood given directly for each
  multiplicity). Flat or nested, directed or undirected, and bipartite
  with `type`. This state is an rgraphtool extension with no graph-tool
  3.9 counterpart.
  [`edge_probabilities()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  gives its exact conditional P(w \> 0), and
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  its mean multiplicities.
- Count measurements for
  [`latent_poisson_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  (milestone 15, step c).
  [`dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  gains the families `"poisson"` (counts with mean w times exposure),
  `"negbin"` (the same mean with a negative binomial shape) and
  `"detection"` (presence or absence, detected with probability 1 -
  exp(-w exposure)). Each takes one row per dyad and sampling occasion,
  a false-positive rate `fp_rate` for dyads without an edge, and
  `default_exposure` for dyads that were looked for and never recorded.
  [`set_dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  replaces measurement parameters or data and keeps the latent network,
  for outer loops over those parameters.
  [`edge_multiplicity_probabilities()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  gives the exact conditional distribution of a dyad’s multiplicity, and
  [`multiplicity_marginals()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  the posterior P(w \> 0), mean and standard deviation per dyad. The
  `edges` of
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  gain `sd_weight`, the posterior standard deviation of the
  multiplicity, for every state.
- Heat-bath dyad updates for
  [`latent_poisson_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  (milestone 15, step d).
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  gains `heat_bath`, the fraction of edge steps that draw a dyad’s
  multiplicity from its exact conditional distribution (default 0.5),
  and `epsilon`, the truncation tolerance of that draw. Multiplicities
  in the tens or hundreds are reached in one step and not by a walk of
  plus or minus one. Other states are unchanged.
- [`set_dyad_measurement()`](https://diogro.github.io/rgraphtool/reference/latent_poisson_block_state.md)
  reuses the grouping of rows by dyad, so replacing exposures or the
  shape in an outer loop costs about half of building the measurement
  again.
- `demo("weighted_reconstruction")` and the article
  [`vignette("weighted-reconstruction")`](https://diogro.github.io/rgraphtool/articles/weighted-reconstruction.md):
  a weighted bipartite network recovered from simulated counts, with an
  outer loop for the negative binomial shape.
- [`latent_multigraph_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  and
  [`latent_multigraph()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  take `type` for bipartite graphs. The Bayesian state then has no
  self-loops (`self_loops` defaults to `is.null(type)`) and type-pure
  groups. The EM runs over cross-type dyads only, with no self-loop term
  or rows and one normalisation per type.

## rgraphtool 0.7.2

- [`llr_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md):
  network reconstruction for any measurement model whose likelihood
  factorises over dyads. The caller gives each dyad’s log-likelihood
  ratio log P(data \| edge) - log P(data \| no edge), for example from
  per-dyad detection probabilities that depend on covariates; unlisted
  dyads default to impossible edges. The graph’s edges set the starting
  latent network. With ratios built from fixed error rates, the
  description length equals `measured_block_state(lp, lq)`. Works with
  `type` for bipartite networks.
- [`set_dyad_llr()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  replaces the ratios of an existing state, keeping its latent network
  and partition, for Gibbs updates of the measurement model’s parameters
  between
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  calls.

## rgraphtool 0.7.1

- [`mixed_measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  takes `lq`, a fixed false-positive rate shared by all dyads, as
  [`measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  does. False-negative rates stay heterogeneous, and hyperparameter
  moves then sample only `alpha` and `beta`.
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  returns `h_samples`, the sampled `(alpha, beta, mu, nu)`, for mixed
  states.
- [`measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`mixed_measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  and
  [`uncertain_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md)
  take a new `type` argument (a vertex property name such as `"type"`
  from
  [`bipartite_graph()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  or a vector) for bipartite network reconstruction. Before, every
  vertex pair was a dyad, so in a bipartite network the same-type pairs
  received the default measurements, the sampler could add same-type
  latent edges, and SBM groups could mix types.
  - Only cross-type pairs are dyads: the measurement likelihood and the
    edge proposals cover the n0 x n1 pairs only.
  - SBM groups hold a single type at every level, the partition prior is
    a product over types and the edge-count prior counts only cross-type
    group pairs. The SBM description length equals
    [`bipartite_description_length()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
    /
    [`nested_bipartite_description_length()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)
    for the same partition.
  - `reconstruct_network(init_sbm = TRUE)` starts from
    `minimize_(nested_)bipartite_blockmodel_dl()`.
  - Without `type`, results are unchanged.
- `cpp_uncertain_*()` internals take a trailing `vtype` argument
  (`integer(0)` for no constraint).
- [`minimize_overlap_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md)
  and
  [`minimize_nested_overlap_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md)
  find overlapping communities joined by bridge vertices. Before, the
  search kept the non-overlapping seed: on four planted communities with
  six bridges it returned 730.9 nats and no overlapping vertex, while
  the planted partition has 682.2. Dissolving the bridge groups one at a
  time passes through states up to 160 nats worse, which greedy steps
  never cross. A new start gives every edge the larger of its endpoints’
  seed groups and then moves edges greedily; it reaches 675.2 nats on
  that network. The new start runs after the others, so the flat search
  never returns a higher description length than before, but fitted
  partitions can change.
- Thread count `"auto"` (in
  [`rgraphtool_set_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.md)
  and `options(rgraphtool.nthreads)`) means every hardware thread up to
  the cap of 256. Before, the option reported the uncapped hardware
  count (448 on a 448-thread machine) while the setter applied 256.

## rgraphtool 0.7.0

- [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md):
  new moves on pairs of items, at every level. Before, a merge was
  proposed only with a group that had no parent, and a split always put
  the new part outside any parent. Once a hierarchy had formed almost no
  merge was proposed (under 1 group in 70 had no parent in three
  expression datasets of 1000 genes) and splits were penalised, so
  chains could not refine the partition they first reached.
  - Split: the new part becomes a root or a child of any group of the
    level above, drawn in proportion to its marginal likelihood there.
  - Merge: the two groups may have any parents.
  - Reshuffle (new): the items of two groups are reallocated between
    them, each group keeping its parent.
  - The second item of the pair is drawn half of the time among the 20
    items most correlated with the first. The choice does not depend on
    the state, so it cancels in the acceptance ratio.
- Effect on those three datasets (16 chains, 2000 sweeps): the log
  posterior is 1300 to 5300 nats higher, and chains hold about twice as
  many blocks (130 to 140 against 65 to 85), most of them smaller.
  Results for the same seed change.
- The moves do not make chains mix: chains still settle at different
  values of the log posterior and agree no better with each other than
  before. Neither a deeper hierarchy (levels above the fourth stay
  empty) nor replicas on fewer coordinates (no exchange is accepted at
  1000 items) changes that. Summarize over chains.
- [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  returns `log_prob` per chain: the log likelihood with every factor
  integrated out and the log prior, per sweep. It matches a dense
  multivariate normal calculation. The trace gains `reshuffle`,
  `tried_reshuffle` and `reshuffle_upper`.
- `block_factor_labels(chain = "all", sample = "consensus")`: the
  consensus over the kept samples of several chains together.
- The sampler matches the enumerated posterior with the new moves (six
  items and two levels, where splits and merges under a parent carry
  most of the mass), and gives the same posterior with the moves on and
  off where enumeration cannot reach (two programs).

## rgraphtool 0.6.8

- `ggplot_hierarchy(size_scale = )`: ggplot2 line widths and point sizes
  are absolute, so they did not shrink with the panel as the base
  version’s do, and plots with several panels (`edge_panel`) were heavy
  and crowded. `size_scale` multiplies line widths and point sizes; by
  default it is 1 for one panel and k^(-3/4) for k panels across or down
  (at least 0.35) with `edge_panel`. Arc labels are scaled by its square
  root.

## rgraphtool 0.6.7

- [`ggplot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md),
  [`ggplot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.md)
  and
  [`ggplot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.md):
  `ggplot2` versions of
  [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md),
  [`plot_marginals()`](https://diogro.github.io/rgraphtool/reference/plot_marginals.md)
  and
  [`plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.md).
  They take the same arguments, draw the same layout and return the
  plot, so legends and labels can be added with `+`. Edges of the
  hierarchy follow the same control points as the base version, drawn as
  B-splines.

## rgraphtool 0.6.6

- `sample_block_factor(layers = , spike = "count")`: a count prior on
  which items of a block are active in each layer. The number of items
  with a non-zero loading is uniform on `0..n` and the set uniform given
  the number, so a block that is wholly on or wholly off in a layer is
  cheap and a half-and-half block is expensive. The sampler matches the
  enumerated posterior at one and two levels, with and without
  merge-split moves.
- What it fixes: two unrelated blocks that are each present in a
  different layer stay apart. In a simulation (three blocks of 15 items,
  50 coordinates per layer, four datasets) the count prior recovered the
  blocks in all four; a fixed spike merged the two one-layer blocks in
  all four, and uniform loadings (`spike = 0`, the default) merged them
  in three. Items of a block that is off in a layer were active there in
  8-16% of sweeps, against 21-32% with a fixed spike.
- What it costs: on pure noise more items pair up by chance than with
  uniform loadings (8% against 3% of items with 300 items and 60
  coordinates; 19% against 15% with 30). And a few items leaving a block
  in one layer are detected weakly: with 3 of 15 items switched off,
  their activity was 0.4-0.7.
- The default stays `spike = 0`.

## rgraphtool 0.6.5

- [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  with `layers` can put a spike at zero on item loadings (`spike`, off
  by default): an item’s loading in a layer is exactly zero with that
  prior probability and uniform on the grid otherwise, given that it is
  not zero in every layer.
  [`block_factor_loadings()`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.md)
  reports `active`, the share of kept sweeps in which the item follows
  the factor in each layer. Experimental: with a fixed spike, two
  unrelated blocks that are each active in a different layer cost
  nothing to merge, and they do merge. With one layer nothing changes.
- The sampler matches the enumerated posterior of the spike model at one
  and two levels, with and without merge-split moves.
- A block with no active item in a layer carries no information about
  its factor there; the level above now treats it as unobserved in that
  layer.
- Cost of the spike on pure noise: more items are grouped by chance.
  With two layers, 300 items and 60 coordinates, 6% of items against 3%
  without the spike and 2% with one layer; with 30 coordinates, 23%, 15%
  and 6%.

## rgraphtool 0.6.4

- [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  keeps the item loadings of every kept sweep (`sample_loadings`, items
  x layers).
- New
  [`block_factor_loadings()`](https://diogro.github.io/rgraphtool/reference/block_factor_loadings.md):
  for a partition of the items, the posterior mean of each item’s signed
  and squared loading on its block’s factor, per layer, with relabelling
  and sign changes between sweeps handled. For items that follow no
  common factor in a layer, the squared loading is much lower than the
  share of variance on their first principal component (0.10 against
  0.33 for four items and 60 coordinates), though not zero.

## rgraphtool 0.6.3

- [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  takes `layers`: a layer (condition) for every column of `Z`. All
  layers share the blocks and the tree above them, and every loading is
  one per layer, so an item that follows its block’s factor in one layer
  only stays in the block with a near-zero loading elsewhere. Given the
  tree the layers are independent, so every evidence is a sum over
  layers. The sampler matches the enumerated two-layer posterior at one
  and two levels, with and without merge-split moves. With one layer,
  results are unchanged for a given seed.

## rgraphtool 0.6.2

- [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)
  no longer draws the tree links from each vertex to its level-0 group,
  matching graph-tool’s `draw_hierarchy()`: the tree starts at the
  level-0 groups. These links covered the edges near the circle.
  `tree_leaves = TRUE` draws them again.
- The tree is drawn more prominently: links of width 2.4 (was 0.8, set
  with the new `tree_lwd`), larger group nodes, over a thin white halo
  that keeps it visible on dense edges.
- [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)
  looks the same at any figure size. Line widths and point sizes scale
  with the circle’s diameter (new `size_scale`; `1` disables it), and
  compact margins (new `mar`) let the circle fill the figure. Arc labels
  that would overlap are left out. The margins are restored on exit;
  draw later labels or legends with the new `annotate` function, which
  runs before that.

## rgraphtool 0.6.1

- `block_factor_labels(sample = "consensus")` returns a chain’s
  consensus partition: the maximum marginal labels after aligning its
  kept samples.
- [`block_factor_robustness()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  now compares the chains’ consensus partitions by default, which is
  steadier than their last samples. `sample = "last"` gives the previous
  behaviour.

## rgraphtool 0.6.0

- New
  [`sample_block_factor()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md):
  posterior sampling of a nested block-factor model, a Gaussian model of
  the rows of a residual matrix with no graph. Items share latent block
  factors, and block factors share factors at higher levels. Item
  correlations are `lambda_i lambda_j Theta[b_i, b_j]`, where `Theta` is
  itself block-factor structured, so anti-correlated blocks and
  core-periphery structure are modelled, not just assortative blocks.
  - Loadings are uniform on a grid and integrated out by the sampler,
    and every level takes the nonparametric partition prior. Nothing is
    thresholded, and the number of blocks is sampled.
  - Items with no shared factor stay singletons: on noise, every item.
  - The sampler is a partially collapsed Gibbs sweep with pair moves
    above the items and merge-split moves at every level. It matches the
    enumerated posterior of small problems with one and two levels, and
    merge-split above the items leaves the sampled posterior unchanged.
  - Memory is O((N + B) df). No N x N or B x B matrix is formed.
- [`block_factor_labels()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  reads labels per level, and
  [`block_factor_robustness()`](https://diogro.github.io/rgraphtool/reference/sample_block_factor.md)
  measures module robustness between independent chains.

## rgraphtool 0.5.6

- [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)
  can mark the groups of one hierarchy level with arcs outside the
  vertex circle: `arc_level = 0` for the vertices’ own groups, `1` for
  the level above, and so on. Each arc is labelled with its group id, or
  with a per-vertex `arc_labels` vector. Level-0 arcs repeat the default
  vertex colours, and coarser levels alternate two greys. `arc_col`,
  `arc_radius`, `arc_lwd`, `arc_label_cex` and `arc_label_radius` adjust
  them, and the returned layout lists the arcs in `$arcs`.

## rgraphtool 0.5.5

- Fixed a deadlock in forked workers. A child forked after the parent
  had started its thread pool (for example
  [`parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.md)
  or [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  with `cores > 1`) inherited the pool’s bookkeeping but not its
  threads. Any call with `nthreads > 1` handed work to threads that did
  not exist and waited forever. Each process now gets its own pool, so
  `cores` x `nthreads` works as documented.

## rgraphtool 0.5.4

- [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)
  draws the hierarchy tree in light blue, the default of graph-tool’s
  `draw_hierarchy()`: `#729fcf` at alpha 0.6 for tree edges and group
  nodes, which have no border. It was firebrick. The new `tree_col`
  argument sets it.
- [`plot_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)
  takes per-edge widths in `edge_lwd` and draws thin edges first.
  [`ggplot_graph()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.md)
  accepts an `edge_lwd` vector with one width per edge, in graph order,
  like `edge_color`.

## rgraphtool 0.5.3

- New edge covariate type `"discrete-negbinomial"` for overdispersed
  counts, in weighted, layered and planted-partition states. It is
  Poisson with an observation-level Gamma(k, k) random effect, so counts
  are negative binomial with size `k`.
  - Microcanonical form: Dirichlet-multinomial given the block-pair
    total.
  - Bayesian form: a Beta prior on the NB probability.
  - At `k = 1` it equals `"discrete-geometric"` exactly.
  - On random graphs without blocks, overdispersed counts fitted as
    `"discrete-poisson"` gave 8-31 spurious blocks. Negative binomial
    gave 1.
  - Pass `params = list(k = )`; there is no default size.
- Weighted minimizers get weight-informed extra starts
  (`spectral_starts = TRUE`, the default) in
  [`minimize_weighted_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md),
  [`minimize_nested_weighted_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md)
  and
  [`minimize_pp_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md).
  - The search proposes merges from neighbouring groups, which carry no
    information when only the weights are structured. It stopped at one
    or two blocks even when the planted partition had a lower
    description length.
  - The extra starts are varimax-rotated (Rohe and Zeng 2023) and
    k-means partitions of the leading eigenvectors of the weight-centred
    adjacency.
  - Each is refined, and the lowest description length is kept, so fits
    never get worse; R’s random state is left unchanged.
  - On graphs whose blocks show only in negative-binomial weights, NMI
    with the planted partition rose from 0.16 to 0.71, and the fits now
    beat the planted partition’s description length on average.
  - Runtime roughly doubles on large graphs.
- Weighted planted-partition states have new validation tests, since
  graph-tool has no weighted PP to compare against:
  - an exact identity with graph-tool’s weighted SBM on the PP buckets;
  - normalization of the weight code over integer weights;
  - detailed balance of weighted PP merge-split.
- Unused helpers no longer trigger compiler warnings (clean builds).

## rgraphtool 0.5.2

- New `pl_weight` argument for
  [`pseudo_normal_block_state()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md):
  a weight on the pseudo-log-likelihood. The default of 1 is
  graph-tool’s model.
  - The pseudo-likelihood sums every vertex’s conditional, so an edge’s
    evidence is counted in both endpoint conditionals. On independent
    pairs the gain from adding an edge was 2.0 times the Gaussian
    likelihood gain.
  - With the quantized weight prior, extra edges cost only about 3 nats.
    A fixed share of null pairs was therefore admitted (about 7.5%),
    whatever the number of samples: 56 false edges among 36 true ones
    with 40 genes and 1000 samples.
  - `pl_weight = 0.5` is the composite-likelihood correction. It removed
    those false edges in simulations and kept full recall when samples
    outnumber genes.
  - The weight scales the data term of the description length, so
    compare description lengths only between states with the same
    `pl_weight`. \# rgraphtool 0.5.1

### Parallel independent starts

- New
  [`parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.md)
  and a `cores` argument run the `nruns` independent starts in forked
  worker processes (default `getOption("rgraphtool.cores", 1L)`). It is
  available in:
  - [`compare_blockmodels()`](https://diogro.github.io/rgraphtool/reference/minimize_blockmodel_dl.md)
  - [`compare_model_classes()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md)
  - [`compare_assortative_models()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
  - [`compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.md)
  - [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)
  - [`compare_ordered_models()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md)
  - the bipartite minimizers
- Each start gets its own seed drawn up front, so results are identical
  for any `cores`.
- Workers run single-threaded, and graphs are re-attached to the states
  they return. On Windows the starts run sequentially.

### Network reconstruction from an empty graph

- PseudoNormal (and other dynamics) reconstruction no longer stops at
  zero edges when edges only pay off jointly.
  - graph-tool’s quantized weight prior charges a one-time entry cost
    when the graph gets its first edge: a 128-nat range constant plus
    discretization terms, about 170 nats. Any single edge gains far
    less, so the greedy search from an empty graph never added one.
  - From an empty graph, the first edge is now judged without the weight
    prior. A sweep that ends worse than where it started reverts to the
    empty graph.
  - The empty graph with fitted node parameters is kept as a fallback,
    so the result is never worse than adding no edges.
  - On a 20-node ring (M = 200), the fit went from 0 edges to the 20
    true edges, and its DL from 5029 to 4843. On two 8-gene GMRF chains,
    gensbm’s `mdl_cov` went from 0 edges to 13/14 (M = 100) and 14/14 (M
    = 400) true edges.
- Weight and node-parameter line searches expand past their +-2 window
  when the optimum lies beyond it, so unscaled data converge in fewer
  sweeps.

### Smaller fixes

- New S3 generic `description_length(state, ...)` for every state
  family, plus `state_blocks(state, level)`,
  [`is_nested_state()`](https://diogro.github.io/rgraphtool/reference/description_length.md)
  and
  [`is_block_state()`](https://diogro.github.io/rgraphtool/reference/description_length.md),
  so callers need no class switches.
- [`shrinkage_covariance()`](https://diogro.github.io/rgraphtool/reference/shrinkage_covariance.md)
  computes its shrinkage intensity over column blocks. Peak memory at N
  = 4000 fell from 1.1 GB to 0.4 GB; results are unchanged (to 1e-13).
- A `parallel_for()` called from inside a parallel region now runs
  serially. Before, it deadlocked on the pool’s non-recursive run lock.
- Portability:
  - The thread RNG no longer needs a 128-bit integer type.
  - Its range reduction now includes Lemire’s rejection step, so it is
    exactly unbiased.
  - The vendored adjacency header no longer includes the deprecated
    `<boost/iterator.hpp>`. The package now builds without compiler
    warnings.
- `.gt` I/O:
  - [`write_gt()`](https://diogro.github.io/rgraphtool/reference/graph_io.md)
    warns, naming the properties, when NA in logical or character
    properties will be written as `FALSE` / `""` (graph-tool has no
    missing values).
  - [`graph_set_vertex_property()`](https://diogro.github.io/rgraphtool/reference/graph.md)
    accepts factors, as
    [`graph_add_edges()`](https://diogro.github.io/rgraphtool/reference/graph.md)
    does, and stores them as character.
  - The remaining round-trip differences are documented in
    [`?read_gt`](https://diogro.github.io/rgraphtool/reference/graph_io.md).

### Layered models with different vertex sets per layer

- New `present` argument (a vertices x layers logical matrix) for the
  independent layers model in:
  - [`layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md)
    and
    [`nested_layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md)
  - the layered and nested layered minimizers
  - [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)
  - [`pp_block_state()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
    and
    [`minimize_pp_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
- Given presence fixes each layer’s vertex set. Present vertices may
  have no edges in that layer, and presence is conditioned on rather
  than encoded, so the layer-membership term is dropped. Use it when
  vertex sets differ by design, for example genes measured in only some
  conditions.
- With presence inferred from the edges (the default, as in graph-tool),
  the independent-layers code over-counts. Summed over all graphs on 3
  vertices, exp(-DL) reached 6.75. With every vertex present it sums to
  exactly 1.
- [`layered_description_length()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md)
  now defaults to `lmemb = is.null(state$present)`.
- `present` is checked when the state is built: every edge endpoint must
  be present in the edge’s layer, and named columns must be the layer
  levels.
- [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)
  now errors with fewer than 2 layers.

### Weighted layered comparisons no longer depend on weight units

- The independent layers model now pools the weight hyperprior over
  layers, in
  [`layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`nested_layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md)
  and the independent
  [`pp_block_state()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md).
- Before, each layer had its own hyperprior and left its own totals
  unencoded. Multiplying all weights by s shifted the
  independent-minus-edge-covariate DL difference by:
  - (C - 1) log s for real-exponential weights;
  - 5 (C - 1) log s for flat real-normal weights. So the
    conserved-vs-rewired verdict depended on the weight units.
- The difference is now exactly invariant for flat layered and PP
  states.
- One fixed offset of -2 log s remains for real-normal weights when the
  top level has a single block pair: always in nested hierarchies, and
  in flat fits only at B = 1. It does not depend on the number of
  layers.
- Single-layer states are unchanged and still match
  [`weighted_block_state()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md).

### Bug fixes from the 0.5.1 review

- Degree description lengths:

  - All SBM families (weighted, layered, planted-partition, ranked,
    bipartite) now share one log q(n, k) table (`src/logq.h`),
    graph-tool’s exact q cache plus `log_q_approx`.
  - The model-specific copies capped the exact table at 2000 edge ends
    and fell back to an incorrect approximation. Degree-corrected
    “distributed” DLs were hundreds to thousands of nats off for blocks
    with more than 2000 edge ends, so the weighted / layered / PP
    minimizers optimized the wrong objective.
  - They now match graph-tool 3.9 exactly. New parity tests are in
    `test-logq-parity.R`.
  - Bipartite states no longer cast an infinite `q_max` to an integer.

- Merge-split MCMC (`multiflip = TRUE`) for weighted, planted-partition
  and layered states now satisfies detailed balance. Against exact
  enumeration of all partitions, total-variation distance dropped from
  0.07-0.15 to the single-node noise level (0.004-0.010). Three errors
  were fixed:

  - Proposal probabilities: the 2^min(n, 50) cap, trivial splits treated
    as redrawn rather than rejected, a 1/C(B, 2) merge-pair probability
    for independent draws, and Gibbs-split proposal probabilities that
    ignored the random launch.
  - The number of merge-split attempts per sweep depended on the current
    B.
  - At finite beta the moves are now an exact uniform-split / pair-merge
    Metropolis-Hastings kernel. Greedy minimization (beta = Inf, and the
    PP minimizer) keeps the Gibbs-guided splits.
  - [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
    [`model_evidence()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md)
    and the posterior-mode `compare_*()` functions were affected. New
    tests are in `test-mcmc-detailed-balance.R`.

- Nested weighted MCMC can now change the number of groups at every
  level below the top.

  - Before, singleton groups were skipped and no move created or removed
    a group, so B was fixed at every level. Posterior samples and
    evidence for nested weighted states were conditional on the starting
    hierarchy.
  - With probability `d` per node visit, a node now either splits off
    into a new group under its group’s parent, or, if it is alone in its
    group, is absorbed into a sibling group (same parent). These two
    moves are exact reverses of each other.
  - The top level is sampled too, with one implicit parent.
  - Against exact enumeration of all 358 three-level hierarchies on 5
    vertices, TV is 0.005.

- Nested weighted and nested layered minimizers keep graph-tool’s
  hierarchy depth, `ceil(log2 N) + 1` levels padded with single-group
  levels, instead of trimming to the shortest stack.

  - As in graph-tool, the number of stored levels is fixed during MCMC,
    and the effective depth adapts within the padding. With a trimmed
    stack the hierarchy could only get shallower.
  - Padding levels have zero description length. Like graph-tool’s
    `print_summary()` / `get_bstack()`,
    [`nested_summary()`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md)
    and the print methods stop at the first single-node level and report
    the padding separately (“3 levels (+4 single-group padding)”).

- PseudoNormal reconstruction:

  - The greedy sweep now optimizes edges before node parameters, as
    graph-tool does (`theta_first = False`).
  - Fitting theta to the empty graph first made every single edge look
    too costly under the quantized `xdist` prior, so reconstruction
    could return 0 edges where graph-tool recovers the network.

- [`shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.md):

  - The threaded top-k scan uses a plain C++ dot-product kernel instead
    of calling BLAS on pool workers, which oversubscribed cores with a
    multithreaded OpenBLAS. Results are bit-identical across thread
    counts, and the scan is 2x faster.
  - `nthreads` is validated.

- [`nested_block_state()`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md):
  user-supplied hierarchies whose labels are not in first-appearance
  order are relabelled consistently. Before, a group could silently get
  the wrong parent.

- `pp_block_state(layers = integer(0), independent = TRUE)` on an
  edgeless graph no longer segfaults.

- `assortativity(categorical = TRUE)` compares exact values; non-integer
  values used to be truncated (0.2 and 0.7 merged). NA values are an
  error.

- Edge weights given to
  [`modularity()`](https://diogro.github.io/rgraphtool/reference/modularity.md),
  [`assortativity()`](https://diogro.github.io/rgraphtool/reference/topology.md)
  and other topology functions must be finite. NA weights, e.g. from
  edges added in a batch without the property, used to return NA
  silently.

- [`graph_add_edges()`](https://diogro.github.io/rgraphtool/reference/graph.md)
  /
  [`graph_set_edge_property()`](https://diogro.github.io/rgraphtool/reference/graph.md):

  - Adding zero edges with properties works.
  - An R-side property on an edgeless graph keeps its length after later
    adds.
  - Factors are stored as character.
  - Changing a property between numeric and non-numeric is an error (it
    used to drop the old values silently).

- `Depends: R (>= 4.3.0)`, the first R release with C++23 support.

- [`pseudo_normal_block_state()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md)
  documents `cov`, `n_eff` and `mean`. `shrink_pcor` is in the pkgdown
  index.

- Version bump marking the layered planted-partition API (`layers` /
  `independent` arguments to
  [`pp_block_state()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
  and
  [`minimize_pp_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  and the `pp_edge_covariates` / `pp_independent_layers` options of
  [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)),
  which landed after the 0.5.0 version number was set. Downstream
  packages that use the layered PP models should require
  `rgraphtool (>= 0.5.1)`.

- New
  [`shrink_pcor()`](https://diogro.github.io/rgraphtool/reference/shrink_pcor.md):
  compiled Schafer-Strimmer shrinkage partial correlations (matches
  [`corpcor::pcor.shrink()`](https://rdrr.io/pkg/corpcor/man/pcor.shrink.html)).
  It uses the Woodbury identity in observation space, so for N \>\> M it
  avoids N x N matrices unless the full matrix is requested. It returns
  selected `pairs` or the `top_k` strongest pairs, and accepts a fixed
  `lambda` and `center = FALSE`. It links R’s BLAS/LAPACK. The `top_k`
  scan is threaded (`nthreads`), and results do not depend on the thread
  count.

- [`shrinkage_covariance()`](https://diogro.github.io/rgraphtool/reference/shrinkage_covariance.md)
  gains `center = TRUE`. Use `center = FALSE` for observations with a
  known zero mean, such as regression residuals: the second-moment
  matrix `x %*% t(x) / M` is shrunk instead of the centred covariance.

## rgraphtool 0.5.0

Feature release adding Gram-matrix GMRF network reconstruction,
multi-threaded weighted and combined layered-weighted SBMs, and weighted
planted-partition community detection.

### Fast `PseudoNormal` Reconstruction & Merge-Split `DynBlockPrior`

- Added
  [`shrinkage_covariance()`](https://diogro.github.io/rgraphtool/reference/shrinkage_covariance.md),
  a zero-dependency analytical Ledoit–Wolf / Schäfer–Strimmer covariance
  shrinkage estimator toward `"diagonal"` or `"identity"` targets for
  passing directly to
  `pseudo_normal_block_state(cov = ..., n_eff = ...)`.

- Added an exact \\O(\deg)\\ sufficient-statistic Gram-matrix
  `PseudoNormal` backend (`cov`, `n_eff` arguments in
  [`pseudo_normal_block_state()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md),
  auto-enabled for sample matrices when \\M \ge 64, N \le 4{,}000\\).

- Extended the precomputed 1D Gram edge-weight optimizer
  (`optimize_edge_weight_pn_gram()`) to both continuous Laplace and
  quantized MDL priors (`xdist = TRUE, tdist = TRUE`) via incremental
  \\O(\log K)\\ `QuantHist` histogram maintenance.

- Parallelized candidate generation (`build_candidates()`) and added
  periodic partial-residual active-set refreshes (`refresh_every` in
  [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md))
  so greedy reconstruction recovers zero-marginal-correlation suppressor
  edges.

- Added `DynBlockPrior::merge_split_sweep()` (`merge_split = TRUE` in
  [`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md))
  with BFS-seeded level-0 splits, local 2-way refinement, same-parent
  merges, and upper-level sweeps to escape single-block traps, plus
  Phase 2 finite-temperature posterior block sampling (`bs_samples` when
  `nsamples > 0`).

### Multi-Threaded Weighted & Combined Layered-Weighted SBMs

- Extracted shared conjugate/microcanonical edge-covariate likelihoods
  and sufficient statistics into `src/weight_cov.h`.
- Parallelized weighted SBM coarsening and flat refinement sweeps via
  `WeightedLevel::virtual_move_const()` and `virtual_merge_const()`, and
  exposed `nthreads` on
  [`minimize_weighted_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md)
  and
  [`minimize_nested_weighted_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/weighted_block_state.md).
- Extended
  [`layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`nested_layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`minimize_layered_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`minimize_nested_layered_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`model_evidence()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md),
  and
  [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)
  to jointly model discrete edge `layers` and edge covariates
  (`weights`, `types`, `params`) under both pooled
  (`independent = FALSE` / `"edge_covariates"`) and layer-stratified
  (`independent = TRUE` / `"independent_layers"`) models, with parallel
  greedy sweeps (`nthreads`) and `Rcpp::Nullable` C++ default bindings.

### Weighted & Layered Planted-Partition SBMs

- Extended
  [`pp_block_state()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  [`minimize_pp_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  [`pp_assortativity()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  [`compare_assortative_models()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  and native PP MCMC
  ([`mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_anneal()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`model_evidence()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md))
  to support edge covariates (`weights`, `types`, `params`), discrete
  edge `layers` (`independent = FALSE` or `TRUE`), and simultaneous
  layered-weighted inference across 2 (`uniform = TRUE`) or \\B + 1\\
  (`uniform = FALSE`) weight buckets per stratum with \\O(\deg(v))\\
  incremental moves.
- Added `pp_edge_covariates`, `pp_independent_layers`,
  `pp_edge_covariates_uniform`, and `pp_independent_layers_uniform`
  options to
  [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md),
  `weight_in_mean` / `weight_out_mean` and per-layer (`*_layer`,
  `err_layer`) diagnostics to
  [`pp_assortativity()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  weighted model dispatch against flat and nested weighted SBMs in
  [`compare_assortative_models()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md),
  and explicit caveats documentation in
  [`?pp_block_state`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)
  (pooled inter-community `out` weights, mean-ordering / sign symmetry
  particularly at \\B = 2\\, and extension beyond upstream `graph-tool`
  3.9).

## rgraphtool 0.4.0

Initial public release of `rgraphtool`, a standalone native R/C++23 port
of Python `graph-tool` 3.9 with zero Python runtime dependency.

### Core Graphs, Property Maps & Interoperability

- Native `boost::adj_list` directed and undirected multigraphs with
  self-loops, parallel edges, and reference-semantics graph, vertex, and
  edge property maps
  ([`graph_create()`](https://diogro.github.io/rgraphtool/reference/graph.md),
  [`graph_set_graph_property()`](https://diogro.github.io/rgraphtool/reference/graph.md),
  [`graph_set_vertex_property()`](https://diogro.github.io/rgraphtool/reference/graph.md),
  [`graph_set_edge_property()`](https://diogro.github.io/rgraphtool/reference/graph.md),
  and
  [`print.rgraphtool_graph()`](https://diogro.github.io/rgraphtool/reference/graph.md)
  with compact ASCII adjacency previews for small graphs).
- Native C++ reader and writer for `graph-tool`’s `.gt` binary format
  ([`read_gt()`](https://diogro.github.io/rgraphtool/reference/graph_io.md),
  [`write_gt()`](https://diogro.github.io/rgraphtool/reference/graph_io.md)),
  supporting version 1, little- and big-endian encoding, all 15 property
  map value types, and automatic gzip/bzip2/xz/zstd compression.
- Lossless bidirectional `igraph` conversion
  ([`as_igraph()`](https://diogro.github.io/rgraphtool/reference/graph_io.md),
  [`from_igraph()`](https://diogro.github.io/rgraphtool/reference/graph_io.md))
  and format-detecting
  [`graph_load()`](https://diogro.github.io/rgraphtool/reference/graph_io.md)
  /
  [`graph_save()`](https://diogro.github.io/rgraphtool/reference/graph_io.md)
  (`.gt`, `.graphml`, `.gml`, `.edgelist`).
- Bundled data loaders for Netzschleuder
  ([`netzschleuder_network()`](https://diogro.github.io/rgraphtool/reference/netzschleuder_network.md)),
  the football benchmark
  ([`football_network()`](https://diogro.github.io/rgraphtool/reference/football_network.md)),
  and the Vacher et al. (2008) ecological fungus–tree dataset
  ([`fungus_tree_network()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md)).

### Bayesian Stochastic Block Model (SBM) Inference

- **Flat & nested (hierarchical) SBMs**: exact microcanonical
  description lengths, multilevel agglomerative minimization, and
  refinement
  ([`block_state()`](https://diogro.github.io/rgraphtool/reference/block_state.md),
  [`minimize_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/minimize_blockmodel_dl.md),
  [`nested_block_state()`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
  [`minimize_nested_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/minimize_nested_blockmodel_dl.md),
  [`compare_blockmodels()`](https://diogro.github.io/rgraphtool/reference/minimize_blockmodel_dl.md)).
- **Posterior MCMC & partition modes**: single-node and merge-split
  MCMC, equilibration, annealing, Hungarian label alignment, vertex
  marginals, consensus estimates, and mode clustering
  ([`mcmc_sweep()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_equilibrate()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`mcmc_anneal()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`sample_posterior()`](https://diogro.github.io/rgraphtool/reference/mcmc_sweep.md),
  [`partition_mode_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md),
  [`mode_cluster_state()`](https://diogro.github.io/rgraphtool/reference/partition_mode_state.md)).
- **Overlapping SBMs & model evidence**: flat and nested overlapping
  SBMs and callback-free Bayesian marginal evidence
  ([`overlap_block_state()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md),
  [`nested_overlap_block_state()`](https://diogro.github.io/rgraphtool/reference/overlap_block_state.md),
  [`model_evidence()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md),
  [`compare_model_classes()`](https://diogro.github.io/rgraphtool/reference/compare_model_classes.md)).
- **Weighted & layered SBMs**: all five Peixoto (2018) edge-covariate
  models (`real-exponential`, `real-normal`, `discrete-geometric`,
  `discrete-poisson`, `discrete-binomial`) with exact
  change-of-variables log-Jacobians
  ([`transform_weights()`](https://diogro.github.io/rgraphtool/reference/graph.md),
  [`compare_weight_models()`](https://diogro.github.io/rgraphtool/reference/compare_weight_models.md)),
  plus edge-covariate and independent-layers SBMs
  ([`layered_block_state()`](https://diogro.github.io/rgraphtool/reference/layered_block_state.md),
  [`compare_layered_models()`](https://diogro.github.io/rgraphtool/reference/compare_layered_models.md)).
- **Assortative, ordered (ranked) & bipartite SBMs**: planted-partition
  SBMs
  ([`pp_block_state()`](https://diogro.github.io/rgraphtool/reference/pp_block_state.md)),
  flat/nested ordered SBMs
  ([`ranked_block_state()`](https://diogro.github.io/rgraphtool/reference/ranked_block_state.md),
  [`plot_ranked_hierarchy()`](https://diogro.github.io/rgraphtool/reference/plot_hierarchy.md)),
  and native microcanonical flat, nested, and weighted bipartite SBMs
  ([`bipartite_graph()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  [`minimize_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  [`minimize_nested_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.md),
  [`plot_bipartite()`](https://diogro.github.io/rgraphtool/reference/plot_bipartite.md)).

### Network Reconstruction

- **Uncertain networks & triadic closure**: measured, mixed-measured,
  uncertain, latent Poisson multigraph, and multi-generation latent
  triadic closure models
  ([`measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`mixed_measured_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`uncertain_block_state()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`latent_multigraph()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`reconstruct_network()`](https://diogro.github.io/rgraphtool/reference/uncertain_block_state.md),
  [`predict_edges()`](https://diogro.github.io/rgraphtool/reference/predict_edges.md),
  [`latent_closure_block_state()`](https://diogro.github.io/rgraphtool/reference/latent_closure_block_state.md),
  [`infer_triadic_closure()`](https://diogro.github.io/rgraphtool/reference/latent_closure_block_state.md)).
- **Reconstruction from dynamics & behavior**: all 10 dynamical models
  (equilibrium/Glauber Ising & continuous Ising, compartmental
  epidemics, Gaussian/linear-normal, and \\q\\-state Potts) with L1
  regularization paths, quantized MDL priors, and native forward
  simulators
  ([`reconstruct_dynamics()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md),
  [`reconstruct_l1_path()`](https://diogro.github.io/rgraphtool/reference/dynamics_block_state.md),
  [`simulate_ising()`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
  [`simulate_epidemics()`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
  [`simulate_normal_dynamics()`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md),
  [`simulate_potts()`](https://diogro.github.io/rgraphtool/reference/simulate_dynamics.md)).

### Centrality, Topology, Random Graphs & Modularity

- Multi-threaded C++23 centrality
  ([`pagerank()`](https://diogro.github.io/rgraphtool/reference/centrality.md),
  [`betweenness()`](https://diogro.github.io/rgraphtool/reference/centrality.md),
  [`closeness()`](https://diogro.github.io/rgraphtool/reference/centrality.md),
  [`eigenvector_centrality()`](https://diogro.github.io/rgraphtool/reference/centrality.md),
  [`katz_centrality()`](https://diogro.github.io/rgraphtool/reference/centrality.md),
  [`hits_centrality()`](https://diogro.github.io/rgraphtool/reference/centrality.md)),
  shortest paths
  ([`shortest_distance()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`shortest_path()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`pseudo_diameter()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`graph_diameter()`](https://diogro.github.io/rgraphtool/reference/topology.md)),
  connectivity
  ([`label_components()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`label_biconnected_components()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`topological_sort()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`is_dag()`](https://diogro.github.io/rgraphtool/reference/topology.md)),
  clustering
  ([`local_clustering()`](https://diogro.github.io/rgraphtool/reference/topology.md),
  [`global_clustering()`](https://diogro.github.io/rgraphtool/reference/topology.md)),
  and
  [`assortativity()`](https://diogro.github.io/rgraphtool/reference/topology.md).
- Fast random graph generators
  ([`random_graph_erdos_renyi()`](https://diogro.github.io/rgraphtool/reference/random_graphs.md),
  [`random_graph_barabasi_albert()`](https://diogro.github.io/rgraphtool/reference/random_graphs.md),
  [`random_graph_watts_strogatz()`](https://diogro.github.io/rgraphtool/reference/random_graphs.md),
  [`random_graph_configuration()`](https://diogro.github.io/rgraphtool/reference/random_graphs.md),
  [`random_graph_sbm()`](https://diogro.github.io/rgraphtool/reference/random_graphs.md)).
- [`modularity()`](https://diogro.github.io/rgraphtool/reference/modularity.md)
  and
  [`maximize_modularity()`](https://diogro.github.io/rgraphtool/reference/modularity.md)
  (with explicit statistical overfitting warnings mirroring
  `graph-tool`’s `ModularityState`).

### Visualization, Scaling & C++ Extensions

- Native Barnes–Hut SFDP layouts
  ([`sfdp_layout()`](https://diogro.github.io/rgraphtool/reference/sfdp_layout.md)),
  standalone zero-dependency HTML5 Canvas animations and interactive BFS
  explorer
  ([`animate_sirs()`](https://diogro.github.io/rgraphtool/reference/animate_sirs.md),
  [`animate_dynamic_layout()`](https://diogro.github.io/rgraphtool/reference/animate_sirs.md),
  [`interactive_bfs()`](https://diogro.github.io/rgraphtool/reference/interactive_bfs.md)),
  base-R/`grid`/`ggplot2` vector/raster plotting
  ([`plot_graph()`](https://diogro.github.io/rgraphtool/reference/plot_graph.md),
  [`graph_grob()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.md),
  [`ggplot_graph()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.md),
  [`save_graph_plot()`](https://diogro.github.io/rgraphtool/reference/plotting_integration.md)),
  and offline cartographic map projections
  ([`plot_graph_map()`](https://diogro.github.io/rgraphtool/reference/plot_graph_map.md)).
- Portable C++23 `std::thread` parallelism
  ([`rgraphtool_set_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.md))
  and a public `<rgraphtool.h>` C++ extension interface
  (`LinkingTo: rgraphtool, Rcpp, BH`,
  [`compile_cpp_extension()`](https://diogro.github.io/rgraphtool/reference/cpp_extensions.md),
  [`kcore_decomposition()`](https://diogro.github.io/rgraphtool/reference/cpp_extensions.md)).
