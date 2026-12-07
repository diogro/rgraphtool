"""Values of the terms ported from graph-tool 4.2, on cases the test fixtures do not cover.
Compare with `Rscript ported_checks.R <lib>`: the two outputs must be identical."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt
def mk(n, edges, directed):
    g = gt.Graph(directed=directed); g.add_vertex(n); g.add_edge_list([(s-1, t-1) for s, t in edges]); return g
# ranked, distance-based, with odd edge counts between groups (the ln 2 term of get_pair_S())
edges = [(1,3),(2,3),(3,1),(1,5),(2,6),(5,2),(3,5),(4,6),(6,3),(4,5),(1,2),(5,6),(6,5),(3,3),(1,6)]
b = [0,0,1,1,2,2,3]
g = mk(7, edges, True)
for u in ([0,1,3,2], [0,0,2,1], [2,1,0,3]):
    for uniq in (False, True):
        for dc in (True, False):
            if uniq and len(set(u)) < 4: continue
            s = gt.RankedBlockState(g, b=g.new_vp("int64_t", vals=b), u=np.array(u), distance=True, unique=uniq, deg_corr=dc)
            print(f"ranked u={''.join(map(str, u))} uniq={int(uniq)} dc={int(dc)} {s.entropy():.9f} {s.entropy(label_dl=False):.9f}")
# layer-membership term alone, for vertices in different sets of layers
edges = [(1,2),(1,2),(1,2),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5),(2,5),(7,8),(8,9),(9,7),(1,9)]
for name, ec in (("a", [1,1,2,1,1,2,2,1,3,3,3,1,4,4,4,2]), ("b", [1,2,3,4,1,2,3,4,1,2,3,4,1,2,3,4]), ("c", [1]*16)):
    for d in (False, True):
        g = mk(10, edges, d)
        s = gt.LayeredBlockState(g, ec=g.new_ep("int", vals=ec), independent=True, b=g.new_vp("int64_t", vals=[0,0,1,1,2,2,2,0,1,2]), deg_corr=True)
        print(f"lmemb {name} d={int(d)} {s.entropy() - s.entropy(lmemb=False):.9f}")
