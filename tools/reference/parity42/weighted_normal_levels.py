import numpy as np, warnings; warnings.filterwarnings("ignore")
import graph_tool.all as gt, graph_tool
print(graph_tool.__version__.split()[0])
edges = [(1,2),(1,2),(1,3),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5)]
w = [-1.2,2.5,0.7,3.1,-0.5,0.9,1.4,-2.1,0.3,1.1,-0.8]
g = gt.Graph(directed=False); g.add_vertex(6); g.add_edge_list([(s-1,t-1) for s,t in edges])
bs = [np.array([0,0,1,1,2,2]), np.array([0,0,1]), np.array([0,0])]
ns = gt.NestedBlockState(g, bs=bs, base_state=gt.WeightedBlockState, base_state_args=dict(rec=[g.new_ep("double", vals=w)], rec_types=["real-normal"], rec_params=[{}], deg_corr=True))
for l in range(3):
    f = lambda **k: round(ns.level_entropy(l, **k), 6)
    print(l, "full", f(), "norec", f(rec=False), "norecdl", f(rec_dl=False), "neither", f(rec=False, rec_dl=False), "nodl", f(dl=False), "nodl,norec", f(dl=False, rec=False))
