import warnings, sys; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt, graph_tool
rs = np.random.RandomState(7); n = 40
out = sys.argv[1]
for d in (False, True):
    e = np.column_stack([rs.randint(0, n, 150), rs.randint(0, n, 150)]); wv = rs.uniform(0.5, 2.0, 150)
    np.savetxt(f"{out}/rg_e{int(d)}.csv", e, fmt="%d", delimiter=","); np.savetxt(f"{out}/rg_w{int(d)}.csv", wv, fmt="%.17g")
    g = gt.Graph(directed=d); g.add_vertex(n); g.add_edge_list(e); w = g.new_ep("double", vals=wv)
    assert all(int(ed.source()) == e[i,0] and int(ed.target()) == e[i,1] for i, ed in zip(range(150), sorted(g.edges(), key=lambda x: g.edge_index[x]))) or not d
    f = lambda v: " ".join(f"{x:.6f}" for x in np.asarray(v.a if hasattr(v, "a") else v, float)[:8])
    k = f"d{int(d)}"
    print(k, "pr", f(gt.pagerank(g, epsilon=1e-13))); print(k, "prw", f(gt.pagerank(g, weight=w, epsilon=1e-13)))
    print(k, "bv", f(gt.betweenness(g)[0])); print(k, "bvw", f(gt.betweenness(g, weight=w)[0]))
    print(k, "cl", f(gt.closeness(g))); print(k, "clw", f(gt.closeness(g, weight=w)))
    print(k, "ev", f(gt.eigenvector(g, epsilon=1e-13)[1])); print(k, "katz", f(gt.katz(g, alpha=0.01, epsilon=1e-13)))
    print(k, "kcore", f(gt.kcore_decomposition(g))); print(k, "sa", f([gt.scalar_assortativity(g, "total")[0]]))
    b = g.new_vp("int", vals=np.arange(n) % 4); print(k, "mod", f([gt.modularity(g, b), gt.modularity(g, b, weight=w, gamma=1.5)]))
    print(k, "nloops", sum(1 for x in e if x[0] == x[1]))
