import warnings; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt, graph_tool
VER = graph_tool.__version__.split()[0]
def mk(n, edges, directed):
    g = gt.Graph(directed=directed); g.add_vertex(n); g.add_edge_list([(s-1, t-1) for s, t in edges]); return g
def terms(st, **extra):
    base = dict(adjacency=False, dl=True, partition_dl=False, degree_dl=False, edges_dl=False, deg_entropy=False, parallel_entropy=False)
    out = {}
    for name, kw in (("adj", dict(adjacency=True)), ("adj+degent", dict(adjacency=True, deg_entropy=True)), ("adj+par", dict(adjacency=True, parallel_entropy=True)),
                     ("part", dict(partition_dl=True)), ("deg", dict(degree_dl=True)), ("edges", dict(edges_dl=True))):
        k = dict(base); k.update(kw); k.update(extra)
        try: out[name] = round(st.entropy(**k), 9)
        except Exception as e: out[name] = "ERR " + str(e)[:60]
    a = out["adj"]
    for n in ("adj+degent", "adj+par"):
        if isinstance(out[n], float): out[n.split("+")[1]] = round(out.pop(n) - a, 9)
    try: out["total"] = round(st.entropy(**extra), 9)
    except Exception as e: out["total"] = str(e)[:50]
    return out
print("VERSION", VER)
edges = [(1,2),(1,2),(1,2),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5),(2,5)]
ec = [1,1,2,1,1,2,2,1,3,3,3,1]; b = [1,1,2,2,3,3,3]
for d in (False, True):
    g = mk(7, edges, d); e = g.new_ep("int", vals=ec)
    for ind in (False, True):
        for dc in (True,):
            st = gt.LayeredBlockState(g, ec=e, independent=ind, b=g.new_vp("int64_t", vals=np.array(b)-1), deg_corr=dc)
            print(f"layered d{int(d)} ind{int(ind)} lmemb1", terms(st))
            print(f"layered d{int(d)} ind{int(ind)} lmemb0", terms(st, lmemb=False))
    st = gt.BlockState(g, b=g.new_vp("int64_t", vals=np.array(b)-1), deg_corr=True)
    print(f"plain   d{int(d)}", terms(st))
cases = [(False, 8, [1,2,1,2,1,3,2,3,2,2,3,4,3,7,4,5,4,6,4,6,5,6,6,6,6,6,7,7], [1,1,1,2,1,1,1,2,1,1,2,3,1,3,3,3,3,3,3,3,3,2,2,2,2,3,3,3]),
         (True, 7, [1,2,1,2,1,3,2,1,2,2,3,4,3,5,4,5,4,6,5,4,5,6,6,6,6,6], [1,2,1,2,1,1,1,2,2,2,1,3,1,2,3,2,3,1,3,2,2,1,1,1,1,2])]
for d, n, e, he in cases:
    edges = list(zip(e[::2], e[1::2])); hes = list(zip(he[::2], he[1::2]))
    g = mk(n, edges, d)
    for orient in ("st", "minmax"):
        bp = g.new_ep("vector<int64_t>")
        for ed, (r, s) in zip(g.edges(), hes):
            u, v = int(ed.source()), int(ed.target())
            bp[ed] = [r-1, s-1] if (orient == "st" or u <= v) else [s-1, r-1]
        for dc in (False, True):
            st = gt.OverlapBlockState(g, b=bp.copy(), deg_corr=dc)
            print(f"overlap d{int(d)} {orient} dc{int(dc)}", terms(st), "uniform:", round(st.entropy(degree_dl_kind="uniform"), 9))
