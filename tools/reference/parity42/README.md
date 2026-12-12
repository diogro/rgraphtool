# Comparison with graph-tool 4.2

The package tests pin values from graph-tool 3.9 (`../pixi.toml`). The scripts
here rerun those cases under graph-tool 4.2, in a second pixi environment, and
report every value that changed. They were used to decide which 4.2 changes to
port; the outcome is summarised in the main `README.md` ("Differences from
graph-tool 4.2").

```sh
cd tools/reference/parity42
pixi install                                  # graph-tool-base 4.2
FX=../../../tests/testthat/fixtures
pixi run python sbm_families.py               # last line: VERSION 4.2 nDIFF 0
pixi run python weighted_modes_uncertain.py $FX /tmp/gtout
pixi run python reconstruction_topology.py
pixi run python ported_checks.py > py.txt && Rscript ported_checks.R > r.txt && diff py.txt r.txt
```

Each script prints one line per value, `OK` when graph-tool reproduces the
value pinned in the package tests and `DIFF` otherwise. All three report no
`DIFF` against the current sources.

| Script | What it compares |
| --- | --- |
| `sbm_families.py` | Description lengths of the flat and nested, planted-partition, ranked, layered and overlapping states |
| `weighted_modes_uncertain.py` | Weighted states, partition modes, and the measured, mixed and uncertain reconstruction states. Needs the fixtures directory and an output directory |
| `reconstruction_topology.py` | Latent multigraph, latent closure and dynamics states, and a summary of the topology functions |
| `entropy_terms.py` | Each term of `BlockState.entropy()` separately |
| `bipartite_nested.py` | The bipartite edge-count prior (`bip_edges_dl`) |
| `weighted_normal_levels.py` | Level entropies of a nested real-normal weighted state |
| `ported_checks.py`, `.R` | The ported terms on cases outside the fixtures: odd edge counts between ranked groups, and vertices present in different sets of layers. The two outputs must be identical |
| `edge_count_prior.py`, `.R` | The priors of `set_edge_count_prior()` against the entropy argument `edge_count_dl`: description lengths and edge probabilities of a measured network. The two outputs must be identical |
| `layered_weighted.py`, `.R` | Layered states with edge covariates, split into the graph and covariate parts. The covariate part is equal for independent layers and differs otherwise (see the main README) |
| `topology_small.py`, `.R`, `topology_random.py`, `.R`, `topology_vectors.py` | Centrality, clustering, components and assortativity on small and random graphs |
| `partition_distances.py` | Writes the fixture `tests/testthat/fixtures/partition_distances_gt42.txt`: the variation of information, the mutual information (normalized and adjusted), the reduced mutual information, the Rand indices and the split-join distance of pairs of partitions, a contingency graph, and overlap centres of flat and nested partitions. Takes the output file |
| `api_signatures.py` | Signatures of the inference classes, to diff between versions |

## Offsets the scripts apply

Three known differences are corrected inside the scripts, so that the rest of
each value can still be compared:

- **Edge-count term of layered states** (`corr(B)` in `sbm_families.py`). Since
  upstream commit `7db0614c`, a `LayeredBlockState` counts this term once, for
  the collapsed graph, and no longer once per layer. This looks like a
  regression and was not ported.
- **Edge-count prior of the reconstruction states.** In 4.2 the states that
  infer a latent graph add a prior for the number of edges by default
  (`edge_count_dl`, `"zipf"` or `"uniform"`). The scripts pass
  `edge_count_dl="none"`. With `sbm=False` the dynamics state still adds it, and
  `reconstruction_topology.py` subtracts it (`nll_minus_count_prior`).
- **Poisson edge-count prior** (`density = TRUE`). In 4.2 this is a term of the
  block state, dropped with `sbm=False`. `weighted_modes_uncertain.py` adds it
  back (`dens4`).
