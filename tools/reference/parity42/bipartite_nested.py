import numpy as np, warnings; warnings.filterwarnings("ignore")
import graph_tool.all as gt
g = gt.Graph(directed=False); g.add_vertex(8); g.add_edge_list([(0,4),(0,4),(0,5),(1,4),(1,6),(2,5),(2,6)])
pc = g.new_vp("int", vals=[0,0,0,0,1,1,1,1]); bs = [np.array([0,0,1,1,2,2,3,3]), np.array([0,0,1,1])]
for ea in ({}, dict(bip_edges_dl=True)):
    ns = gt.NestedBlockState(g, bs=bs, base_state_args=dict(deg_corr=True, pclabel=pc, entropy_args=ea))
    print("4.2 nested bip", ea, [round(ns.level_entropy(l), 9) for l in range(len(ns.levels))], round(ns.entropy(), 9), [len(set(l.b.a)) for l in ns.levels])
