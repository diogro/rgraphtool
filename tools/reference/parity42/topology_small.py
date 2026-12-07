import warnings; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt, graph_tool
print("VERSION", graph_tool.__version__.split()[0])
rs = np.random.RandomState(7)
e = np.column_stack([rs.randint(0, 40, 150), rs.randint(0, 40, 150)])
for d in (False, True):
    g = gt.Graph(directed=d); g.add_vertex(40); g.add_edge_list(e)
    ge = g.get_edges()
    print("edge order preserved", d, bool((ge == e).all()) if d else bool((np.sort(ge, 1) == np.sort(e, 1)).all()))
def mk(n, edges, directed):
    g = gt.Graph(directed=directed); g.add_vertex(n); g.add_edge_list(edges); return g
tri = [(0,1),(1,2),(2,0),(2,3)]
cases = dict(simple=tri, loop=tri+[(3,3)], par=tri+[(0,1)], loop_par=tri+[(3,3),(0,1)], isolated=tri)
for name, ed in cases.items():
    for d in (False, True):
        g = mk(6 if name == "isolated" else 4, ed, d)
        r = lambda v: np.round(np.asarray(v.a if hasattr(v, "a") else v, float), 6).tolist()
        out = dict(pr=r(gt.pagerank(g, epsilon=1e-12)), lc=r(gt.local_clustering(g)), gc=r(gt.global_clustering(g)[:2]),
                   bv=r(gt.betweenness(g)[0]), sa=r(gt.scalar_assortativity(g, "total")), ca=r(gt.assortativity(g, g.new_vp("int", vals=np.arange(g.num_vertices()) % 2))),
                   bic=r(gt.label_biconnected_components(g)[0]), art=r(gt.label_biconnected_components(g)[1]), cl=r(gt.closeness(g)))
        for k, v in out.items(): print(f"{name}.d{int(d)}.{k} {v}")
