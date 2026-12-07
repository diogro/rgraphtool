import warnings; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt
edges = [(1,2),(1,2),(1,2),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5),(2,5),(7,8),(8,9),(9,7),(1,9)]
ec = [1,1,2,1,1,2,2,1,3,3,3,1,4,4,4,2]
w = [0.3,1.2,0.8,2.1,0.4,1.5,0.2,0.9,1.1,0.6,2.0,0.05,1.7,0.3,0.9,1.4]
b = [0,0,1,1,2,2,2,0,1,2]
for tp, pr in (("real-exponential", dict(alpha=1.0, beta=0.8)), ("real-normal", dict(m0=0.2, k0=1.0, v0=1.5, nu0=3.0))):
  for d in (False, True):
    g = gt.Graph(directed=d); g.add_vertex(10); g.add_edge_list([(s-1,t-1) for s,t in edges])
    bp = lambda: g.new_vp("int64_t", vals=b); rec = lambda: dict(rec=[g.new_ep("double", vals=w)], rec_types=[tp], rec_params=[pr])
    ws = gt.WeightedBlockState(g, b=bp(), deg_corr=True, **rec()); bs = gt.BlockState(g, b=bp(), deg_corr=True)
    out = [f"W-B={ws.entropy()-bs.entropy():.6f}"]
    for indep in (False, True):
        lw = gt.LayeredWeightedBlockState(g, ec=g.new_ep("int", vals=ec), independent=indep, b=bp(), deg_corr=True, **rec())
        l = gt.LayeredBlockState(g, ec=g.new_ep("int", vals=ec), independent=indep, b=bp(), deg_corr=True)
        out.append(f"indep{int(indep)}: LW={lw.entropy():.6f} L={l.entropy():.6f} LW-L={lw.entropy()-l.entropy():.6f}")
    print("py", tp, int(d), " ".join(out))
