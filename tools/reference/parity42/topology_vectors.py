import warnings, sys; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt, graph_tool
out = {}
for d in (0, 1):
    e = np.loadtxt(f"{sys.argv[1]}/rg_e{d}.csv", delimiter=",", dtype=int); wv = np.loadtxt(f"{sys.argv[1]}/rg_w{d}.csv")
    g = gt.Graph(directed=bool(d)); g.add_vertex(40); g.add_edge_list(e); w = g.new_ep("double", vals=wv)
    A = lambda v: np.asarray(v.a if hasattr(v, "a") else v, float).copy()
    out[f"d{d}.pr"] = A(gt.pagerank(g, epsilon=1e-13)); out[f"d{d}.prw"] = A(gt.pagerank(g, weight=w, epsilon=1e-13))
    out[f"d{d}.bv"] = A(gt.betweenness(g)[0]); out[f"d{d}.be"] = A(gt.betweenness(g)[1]); out[f"d{d}.bvw"] = A(gt.betweenness(g, weight=w)[0])
    out[f"d{d}.cl"] = A(gt.closeness(g)); out[f"d{d}.clw"] = A(gt.closeness(g, weight=w)); out[f"d{d}.clh"] = A(gt.closeness(g, harmonic=True))
    out[f"d{d}.ev"] = A(gt.eigenvector(g, epsilon=1e-13)[1]); out[f"d{d}.katz"] = A(gt.katz(g, alpha=0.01, epsilon=1e-13)); out[f"d{d}.hits"] = A(gt.hits(g, epsilon=1e-13)[1])
    out[f"d{d}.lc"] = A(gt.local_clustering(g)); out[f"d{d}.gc"] = A(gt.global_clustering(g)[:2]); out[f"d{d}.kcore"] = A(gt.kcore_decomposition(g))
    out[f"d{d}.comp"] = A(gt.label_components(g)[0]); out[f"d{d}.sa"] = A(gt.scalar_assortativity(g, "total")); out[f"d{d}.ca"] = A(gt.assortativity(g, g.new_vp("int", vals=np.arange(40) % 3)))
    out[f"d{d}.dist0"] = A(gt.shortest_distance(g, source=g.vertex(0))); out[f"d{d}.dist0w"] = A(gt.shortest_distance(g, source=g.vertex(0), weights=w))
    b = g.new_vp("int", vals=np.arange(40) % 4); out[f"d{d}.mod"] = np.array([gt.modularity(g, b), gt.modularity(g, b, weight=w, gamma=1.5)])
    # loop-free simple version for modularity
    keep = e[e[:, 0] != e[:, 1]]; g2 = gt.Graph(directed=bool(d)); g2.add_vertex(40); g2.add_edge_list(keep)
    out[f"d{d}.mod_noloop"] = np.array([gt.modularity(g2, g2.new_vp("int", vals=np.arange(40) % 4))])
np.savez(sys.argv[2], **out)
