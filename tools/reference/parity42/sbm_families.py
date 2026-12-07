import sys, warnings, traceback, itertools
warnings.filterwarnings("ignore")
import numpy as np
import graph_tool.all as gt
import graph_tool
VER = graph_tool.__version__.split()[0]
TOL = 1e-9
nbad = 0
def chk(key, val, pin=None, adj=0.0, tol=None):
    """adj: a known, documented offset of graph-tool from rgraphtool, added before comparing"""
    global nbad
    val = float(val) + adj
    if adj: key += f"[+{adj:.6f}]"
    if pin is None:
        print(f"VAL  {key} {val:.12f}")
    else:
        ok = abs(val - pin) <= (tol or TOL) * max(1, abs(pin)) or (val == pin)
        nbad += (not ok)
        print(f"{'OK  ' if ok else 'DIFF'} {key} got={val:.12f} pinned={pin:.12f} d={val-pin:.3e}")
def section(f):
    print(f"## {f.__name__}")
    try: f()
    except Exception as e:
        print(f"ERR  {f.__name__}: {type(e).__name__}: {e}")
        traceback.print_exc(limit=2, file=sys.stdout)
def mk(n, edges, directed, one=True):
    g = gt.Graph(directed=directed); g.add_vertex(n)
    g.add_edge_list([(s-1, t-1) for s, t in edges] if one else edges)
    return g
def vp(g, b, one=True, t="int"): return g.new_vp(t, vals=np.asarray(b) - (1 if one else 0))

def block_small():
    edges = [(1,2),(1,2),(2,1),(3,3),(3,2)]
    exp = [(12.86636600121904, 12.108680299521524, 12.48597453066299),
           (14.134877326682545, 13.559513181778986, 14.475803913653138)]
    for d in (0, 1):
        g = mk(4, edges, bool(d)); b = vp(g, [2,1,2,1])
        chk(f"small.d{d}.ndc", gt.BlockState(g, b=b, deg_corr=False).entropy(), exp[d][0])
        s = gt.BlockState(g, b=b, deg_corr=True)
        chk(f"small.d{d}.dc", s.entropy(), exp[d][1])
        chk(f"small.d{d}.dcu", s.entropy(degree_dl_kind="uniform"), exp[d][2])
    for d in (False, True):
        g = gt.Graph(directed=d); g.add_vertex(2)
        chk(f"isolated2.d{int(d)}", gt.BlockState(g, b=g.new_vp("int")).entropy(), np.log(2))

def det_graph(directed):
    i = np.arange(6000)
    g = gt.Graph(directed=directed); g.add_vertex(500)
    g.add_edge_list(np.column_stack([(i*37) % 500, (i*91 + i//7) % 500]))
    return g
def block_large():
    exp = {False: dict(b7=(27048.496594042845, 27072.852331269158, 27848.159893970857),
                       b1=(25991.747236254370, 25661.044645038299, 26801.056938900543)),
           True: dict(b7=(31209.882382833843, 30585.907881270374, 32484.836649346966),
                      b1=(30112.022541507242, 28948.702463654743, 31402.346837379966))}
    for d in (False, True):
        g = det_graph(d)
        for name, bb in (("b7", np.arange(500) % 7), ("b1", np.zeros(500, int))):
            b = g.new_vp("int", vals=bb)
            chk(f"large.d{int(d)}.{name}.ndc", gt.BlockState(g, b=b, deg_corr=False).entropy(), exp[d][name][0])
            s = gt.BlockState(g, b=b, deg_corr=True)
            chk(f"large.d{int(d)}.{name}.dc", s.entropy(), exp[d][name][1])
            chk(f"large.d{int(d)}.{name}.dcu", s.entropy(degree_dl_kind="uniform"), exp[d][name][2])
def nested_large():
    bs = [np.arange(500) % 7, np.array([0,0,1,1,2,2,2]), np.array([0,0,1]), np.array([0,0]), np.array([0])]
    exp = {False: (27066.766756086003, 27091.122493312316, 27866.430056014018),
           True: (31231.814072219378, 30607.839570655913, 32506.768338732512)}
    for d in (False, True):
        g = det_graph(d)
        s = gt.NestedBlockState(g, bs=bs, base_state_args=dict(deg_corr=False))
        chk(f"nested.d{int(d)}.ndc", s.entropy(), exp[d][0])
        s = gt.NestedBlockState(g, bs=bs, base_state_args=dict(deg_corr=True))
        chk(f"nested.d{int(d)}.dc", s.entropy(), exp[d][1])
        chk(f"nested.d{int(d)}.dcu", s.entropy(degree_dl_kind="uniform"), exp[d][2])
def logq():
    from graph_tool.inference import libgraph_tool_inference as lib
    cases = [(12000, 500, 269.42500134819056), (30000, 3000, 432.0437406347449),
             (12000, 5, 29.604268704426026), (20000, 20, 106.59874044010199),
             (50000, 100, 353.11435660817136), (13188, 4941, 283.1508623375297),
             (13188, 13188, 283.1508623375297), (50000, 40000, 560.8183421646834)]
    for n, k, v in cases: chk(f"logq_approx.{n}.{k}", lib.log_q_approx(n, k), v)
def bipartite():
    edges = [(1,5),(1,5),(1,6),(2,5),(2,7),(3,6),(3,7)]
    blocks = [1,1,2,2,3,3,4,4]; typ = [0,0,0,0,1,1,1,1]
    for d, ed, exp in ((False, edges, (26.374574699861881, 25.799210554958321, 25.117357381017133)),
                       (True, edges + [(6,2)], (31.518799077226220, 30.943434932322660, 30.261581758381475))):
        g = mk(8, ed, d); b = vp(g, blocks); pc = vp(g, typ, False)
        s = gt.BlockState(g, b=b, pclabel=pc, deg_corr=True)
        chk(f"bip.d{int(d)}.dc", s.entropy(), exp[0]); chk(f"bip.d{int(d)}.dcu", s.entropy(degree_dl_kind="uniform"), exp[1])
        chk(f"bip.d{int(d)}.ndc", gt.BlockState(g, b=b, pclabel=pc, deg_corr=False).entropy(), exp[2])
        if not d:
            for kw in ({}, dict(bip_edges_dl=True)):
                try:
                    print("   flat bip kw", kw, repr(s.entropy(**kw)), "R: uni 26.374574699861881, bip-uni =", float(__import__("scipy.special").special.gammaln(11)-__import__("scipy.special").special.gammaln(8)-__import__("scipy.special").special.gammaln(4) - (__import__("scipy.special").special.gammaln(17)-__import__("scipy.special").special.gammaln(8)-__import__("scipy.special").special.gammaln(10))))
                except Exception as e: print("   flat bip kw", kw, "ERR", e)
                for nl in (2, 3):
                    try:
                        ns = gt.NestedBlockState(g, bs=[np.array(blocks)-1, np.array([0,0,1,1]), np.array([0, 0])][:nl],
                                                 base_state_args=dict(deg_corr=True, pclabel=pc))
                        print("   nested bip nl", nl, kw, [ns.level_entropy(l, **kw) for l in range(len(ns.levels))], ns.entropy(**kw), "pinned 17.02970343492809 6.173786103901936")
                    except Exception as e: print("   nested bip kw", kw, "ERR", e)
def ranked():
    edges = [(1,2),(1,2),(2,1),(1,1),(1,3),(2,3),(2,4),(3,2),(3,4),(3,5),(4,5),(4,6),(5,6),(6,5),(6,4),(1,5),(5,1),(6,6)]
    b = [1,1,2,2,3,3,4]; bs = [np.array(b)-1, np.array([0,0,1,1]), np.array([0,0])]
    g = mk(7, edges, True)
    ref = [((0,0,2,1),0,0,1,56.823150531968,51.476043001251,62.420457041883,(41.462884593076,15.017401196086,5.940171252720)),
     ((0,0,2,1),0,0,0,53.148662323888,47.801554793170,58.745968833802,(37.788396384996,15.017401196086,5.940171252720)),
     ((0,0,2,1),1,0,1,56.733538373279,51.386430842561,62.330844883193,(41.373272434387,15.017401196086,5.940171252720)),
     ((0,0,2,1),1,0,0,53.059050165198,47.711942634481,58.656356675113,(37.698784226307,15.017401196086,5.940171252720)),
     ((0,1,3,2),0,0,1,56.581988475151,51.234880944434,62.179294985066,(41.221722536259,15.017401196086,5.940171252720)),
     ((0,1,3,2),0,0,0,52.907500267071,47.560392736353,58.504806776985,(37.547234328179,15.017401196086,5.940171252720)),
     ((0,1,3,2),0,1,1,51.234880944434,51.234880944434,56.832187454348,(35.874615005542,15.017401196086,5.940171252720)),
     ((0,1,3,2),0,1,0,47.560392736353,47.560392736353,53.157699246268,(32.200126797461,15.017401196086,5.940171252720)),
     ((0,1,3,2),1,0,1,56.851321408935,51.504213878218,62.448627918850,(41.491055470043,15.017401196086,5.940171252720)),
     ((0,1,3,2),1,0,0,53.176833200855,47.829725670137,58.774139710769,(37.816567261963,15.017401196086,5.940171252720)),
     ((0,1,3,2),1,1,1,54.877240382913,51.321892321424,60.474546892827,(39.516974444021,15.017401196086,5.940171252720)),
     ((0,1,3,2),1,1,0,51.202752174832,47.647404113343,56.800058684747,(35.842486235940,15.017401196086,5.940171252720))]
    for i, (u, dist, uniq, dc, flat, nolbl, nest, lv) in enumerate(ref):
        k = f"ranked.{i}.u{''.join(map(str,u))}.dist{dist}.uniq{uniq}.dc{dc}"
        try:
            s = gt.RankedBlockState(g, b=vp(g, b, t="int64_t"), u=np.array(u, float) if dist else np.array(u), distance=bool(dist), unique=bool(uniq), deg_corr=bool(dc))
            chk(k + ".flat", s.entropy(), flat); chk(k + ".nolbl", s.entropy(label_dl=False), nolbl)
        except Exception as e: print("ERR ", k, "flat", e)
        try:
            ns = gt.NestedBlockState(g, bs=bs, base_state=gt.RankedBlockState,
                                     base_state_args=dict(u=np.array(u), distance=bool(dist), unique=bool(uniq), deg_corr=bool(dc)))
            chk(k + ".nest", ns.entropy(), nest)
            for l in range(3): chk(k + f".lv{l}", ns.level_entropy(l), lv[l])
        except Exception as e: print("ERR ", k, "nest", e)
def layered():
    edges = [(1,2),(1,2),(1,2),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5),(2,5)]
    ec = [1,1,2,1,1,2,2,1,3,3,3,1]; b = [1,1,2,2,3,3,3]; bs = [np.array(b)-1, np.array([0,0,1]), np.array([0,0])]
    ref = """F F T d 42.115728394612 42.115728394612 46.252748520003 23.922126936827 9.692766521220 12.637855061956
F F T u 42.434182125730 42.434182125730 46.571202251122 24.240580667946 9.692766521220 12.637855061956
F F F d 41.717814876268 41.717814876268 45.854835001659 23.524213418483 9.692766521220 12.637855061956
F F F u 41.717814876268 41.717814876268 45.854835001659 23.524213418483 9.692766521220 12.637855061956
F T T d 49.785623725641 37.859264982913 50.926911577479 31.592022267857 8.999619340661 10.335269968962
F T T u 51.695166230526 39.768807487798 52.836454082363 33.501564772741 8.999619340661 10.335269968962
F T F d 48.726476320559 36.800117577831 49.867764172396 30.532874862774 8.999619340661 10.335269968962
F T F u 48.726476320559 36.800117577831 49.867764172396 30.532874862774 8.999619340661 10.335269968962
T F T d 51.272265537362 51.272265537362 55.401647610257 29.045674336345 11.233211562168 15.122761711744
T F T u 51.110563267771 51.110563267771 55.239945340665 28.883972066754 11.233211562168 15.122761711744
T F F d 49.909687702860 49.909687702860 54.039069775754 27.683096501843 11.233211562168 15.122761711744
T F F u 49.909687702860 49.909687702860 54.039069775754 27.683096501843 11.233211562168 15.122761711744
T T T d 58.357888022789 46.431529280061 58.798390641570 36.131296821773 10.540064381608 12.127029438190
T T T u 57.494841805434 45.568483062706 57.935344424215 35.268250604417 10.540064381608 12.127029438190
T T F d 56.918349147151 44.991990404423 57.358851765931 34.691757946134 10.540064381608 12.127029438190
T T F u 56.918349147151 44.991990404423 57.358851765931 34.691757946134 10.540064381608 12.127029438190"""
    for line in ref.splitlines():
        f = line.split(); d, ind, dc = (x == "T" for x in f[:3]); dk = "distributed" if f[3] == "d" else "uniform"
        v = list(map(float, f[4:])); k = "layered." + "".join(f[:4])
        g = mk(7, edges, d); e = g.new_ep("int", vals=ec)
        # graph-tool >= 3.10 uses the edge-count term of the collapsed graph, lbinom(P + E - 1, E),
        # where 3.9 and rgraphtool use the per-layer one, sum_l lbinom(P + E_l - 1, E_l) + lbinom(E - 1, L - 1)
        # (see README.md). The offset is added to the graph-tool value where the term enters:
        # with B = 3 groups in the flat state, and B = 1 at the top of the hierarchy.
        from scipy.special import gammaln
        lb = lambda n, k: float(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1))
        El = [ec.count(l) for l in sorted(set(ec))]; Et = sum(El)
        def corr(B):
            if VER < "3.10" and not VER.startswith("4"): return 0.0
            P = B * B if d else B * (B + 1) // 2
            return sum(lb(P + x - 1, x) for x in El) + lb(Et - 1, len(El) - 1) - lb(P + Et - 1, Et)
        try:
            s = gt.LayeredBlockState(g, ec=e, independent=ind, b=vp(g, b, t="int64_t"), deg_corr=dc)
            chk(k + ".flat", s.entropy(degree_dl_kind=dk), v[0], corr(3)); chk(k + ".nolm", s.entropy(degree_dl_kind=dk, lmemb=False), v[1], corr(3))
        except Exception as ex: print("ERR ", k, "flat", ex)
        try:
            ns = gt.NestedBlockState(g, bs=bs, base_state=gt.LayeredBlockState, base_state_args=dict(ec=e, independent=ind, deg_corr=dc))
            chk(k + ".nest", ns.entropy(degree_dl_kind=dk), v[2], corr(1))
            for l in range(3): chk(k + f".lv{l}", ns.level_entropy(l, degree_dl_kind=dk), v[3 + l], corr(1) if l == 2 else 0.0)
        except Exception as ex: print("ERR ", k, "nest", ex)
def overlap():
    cases = [(False, 8, [1,2,1,2,1,3,2,3,2,2,3,4,3,7,4,5,4,6,4,6,5,6,6,6,6,6,7,7],
              [1,1,1,2,1,1,1,2,1,1,2,3,1,3,3,3,3,3,3,3,3,2,2,2,2,3,3,3],
              (48.556964630937, 51.145362654856, 52.955471262752, 53.165226009495, 55.753624033414)),
             (True, 7, [1,2,1,2,1,3,2,1,2,2,3,4,3,5,4,5,4,6,5,4,5,6,6,6,6,6],
              [1,2,1,2,1,1,1,2,2,2,1,3,1,2,3,2,3,1,3,2,2,1,1,1,1,2],
              (53.121770017515, 51.971229710038, 57.382875761893, 57.137790380821, 55.987250073344))]
    for d, n, e, he, exp in cases:
        edges = list(zip(e[::2], e[1::2])); hes = list(zip(he[::2], he[1::2]))
        g = mk(n, edges, d)
        def bprop():
            b = g.new_ep("vector<int64_t>")
            # the R fixtures list the labels as (block at the lower vertex index, block at the higher)
            for ed, (r, s) in zip(g.edges(), hes): b[ed] = [r-1, s-1] if int(ed.source()) <= int(ed.target()) else [s-1, r-1]
            return b
        k = f"overlap.d{int(d)}"
        chk(k + ".ndc", gt.OverlapBlockState(g, b=bprop(), deg_corr=False).entropy(), exp[0])
        s = gt.OverlapBlockState(g, b=bprop(), deg_corr=True)
        chk(k + ".dc", s.entropy(), exp[1]); chk(k + ".dcu", s.entropy(degree_dl_kind="uniform"), exp[2])
        for dc, pin in ((False, exp[3]), (True, exp[4])):
            try:
                ns = gt.NestedBlockState(g, bs=[bprop(), np.array([0,1,0]), np.array([0,0])], base_state=gt.OverlapBlockState,
                                         base_state_args=dict(deg_corr=dc))
                chk(k + f".nest.dc{int(dc)}", ns.entropy(), pin)
            except Exception as ex: print("ERR ", k, "nest", ex)
def pp():
    edges = [(1,2),(1,2),(1,3),(1,1),(2,3),(3,4),(4,5),(4,5),(5,6),(6,4),(5,5)]; b = [1,1,1,2,2,2,3]
    S = [30.045371343521,30.323239794524,27.804380235024,27.804380235024,31.312410400664,31.590278851668,29.071419292167,29.071419292167,
         36.369463674785,36.924625112371,34.042704860064,34.042704860064,37.636502731928,38.191664169514,35.309743917207,35.309743917207]
    for (d, unif, dc, dk), pin in zip(itertools.product((False, True), (False, True), (True, False), ("distributed", "uniform")), S):
        g = mk(7, edges, d)
        s = gt.PPBlockState(g, b=vp(g, b, t="int64_t"), uniform=unif, deg_corr=dc)
        chk(f"pp.d{int(d)}.unif{int(unif)}.dc{int(dc)}.{dk[:4]}", s.entropy(degree_dl_kind=dk), pin)
def kcore():
    g = mk(8, [(1,2),(2,3),(3,1),(1,4),(2,4),(3,4),(4,5),(5,6),(6,6),(4,5)], False)
    print("   kcore.u", list(gt.kcore_decomposition(g).a), "pinned [3,3,3,3,3,3,0,0]")
    gd = mk(6, [(1,2),(2,3),(3,1),(1,3),(2,1),(3,2),(3,4),(4,5),(5,4)], True)
    print("   kcore.d", list(gt.kcore_decomposition(gd).a), "pinned [4,4,4,2,2,0]")
def topo():
    g = mk(6, [(1,2),(2,3),(3,1),(3,4),(4,5),(5,6),(6,4)], False)
    w = g.new_ep("double", vals=[1.0,2.0,1.5,0.5,1.0,2.5,1.0])
    for v, p in zip(gt.pagerank(g).a, [0.1459854048150547,0.1459854048150547,0.20802919036989048,0.20802919036989048,0.1459854048150547,0.1459854048150547]): chk("pagerank", v, p)
    for v, p in zip(gt.pagerank(g, weight=w).a, [0.13673284247841072,0.16001584613443584,0.2082978127770684,0.13463701083097024,0.18015824388955728,0.18015824388955728]): chk("pagerank.w", v, p)
    vb, eb = gt.betweenness(g)
    for v, p in zip(vb.a, [0,0,.6,.6,0,0]): chk("betw.v", v, p)
    for v, p in zip(sorted(eb.a), sorted([1/15,4/15,4/15,9/15,4/15,1/15,4/15])): chk("betw.e", v, p)
    for v, p in zip(gt.closeness(g).a, [.5,.5,5/7,5/7,.5,.5]): chk("closeness", v, p)
    ev, x = gt.eigenvector(g); chk("eigenvalue", ev, 2.4142135623730754)
    for v, p in zip(x.a, [0.3535534,0.3535534,0.5,0.5,0.3535534,0.3535534]): chk("eigvec", v, p, tol=1e-6)
    for v, p in zip(gt.local_clustering(g).a, [1,1,1/3,1/3,1,1]): chk("local_clust", v, p)
    gc = gt.global_clustering(g); chk("global_clust", gc[0], 0.6); chk("global_clust.se", gc[1], 0.18445509900106602)
    b = vp(g, [1,1,1,2,2,2])
    chk("modularity", gt.modularity(g, b), 5/14); chk("modularity.g2", gt.modularity(g, b, gamma=2.0), -2/14)
    chk("modularity.w", gt.modularity(g, b, weight=w), 8.5/19)
for f in (block_small, block_large, nested_large, logq, bipartite, ranked, layered, overlap, pp, kcore, topo): section(f)
print(f"VERSION {VER} nDIFF {nbad}")
