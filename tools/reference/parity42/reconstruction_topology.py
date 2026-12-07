import sys, warnings, traceback
warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt, graph_tool
VER = graph_tool.__version__.split()[0]
V4 = VER >= "4"
def section(f):
    print(f"## {f.__name__}")
    try: f()
    except Exception as e:
        print(f"ERR  {f.__name__}: {type(e).__name__}: {e}"); traceback.print_exc(limit=3, file=sys.stdout)
def tryv(f):
    try: return round(float(f()), 10)
    except Exception as e: return "ERR:" + str(e)[:70]
def P(key, v): print(f"VAL {key} {v}")
def mk(n, edges, directed):
    g = gt.Graph(directed=directed); g.add_vertex(n); g.add_edge_list([(s-1, t-1) for s, t in edges]); return g
NONE = dict(edge_count_dl="none") if V4 else {}
B7 = [1,1,1,2,2,2,3]; BS7 = [np.array(B7)-1, np.array([0,0,1]), np.array([0,0])]
def m10(directed):
    g = mk(7, [(1,2),(2,3),(3,1),(4,5),(5,6),(6,4),(3,4)], directed)
    return g, g.new_ep("int", vals=[3,3,2,4,3,2,1]), g.new_ep("int", vals=[3,2,2,4,3,1,1]), g.new_ep("double", vals=[0.95,0.85,0.90,0.99,0.80,0.70,0.40])
def mkstate(cls, g, nest, **kw):
    sa = dict(bs=BS7, base_state_args=dict(deg_corr=True)) if nest else dict(b=g.new_vp("int64_t", vals=np.array(B7)-1), deg_corr=True)
    return cls(g, nested=nest, state_args=sa, **kw)
def uncertain_none():
    # same quantities as the R tests, with the 4.x edge-count prior switched off
    for d in (False, True):
        for nest in (False, True):
            g, n, x, q = m10(d); k = f"d{int(d)}.nest{int(nest)}"
            for nm, st in (("measured", mkstate(gt.MeasuredBlockState, g, nest, n=n, x=x, n_default=2, x_default=0, self_loops=False, fn_params=dict(alpha=1.5, beta=2.5), fp_params=dict(mu=1.2, nu=3.0))),
                           ("mixed", mkstate(gt.MixedMeasuredBlockState, g, nest, n=n, x=x, n_default=2, x_default=0, fn_params=dict(alpha=1.5, beta=10.0), fp_params=dict(mu=1.2, nu=12.0))),
                           ("uncertain", mkstate(gt.UncertainBlockState, g, nest, q=q, q_default=0.02)),
                           ("latmulti", mkstate(gt.LatentMultigraphBlockState, g, nest))):
                P(f"{nm}.{k}.tot", tryv(lambda: st.entropy(**NONE)))
                P(f"{nm}.{k}.dens", tryv(lambda: st.entropy(sbm=False, density=True, aE=2.0) if not V4 else st.entropy(sbm=False, edge_count_dl="poisson", aE=2.0)))
                P(f"{nm}.{k}.dens_sbm", tryv(lambda: st.entropy(density=True, aE=2.0)))
                P(f"{nm}.{k}.ep03", tryv(lambda: st.get_edge_prob(0, 3, entropy_args=dict(NONE))))
                P(f"{nm}.{k}.ep23", tryv(lambda: st.get_edge_prob(2, 3, entropy_args=dict(NONE))))
                P(f"{nm}.{k}.add01", tryv(lambda: st.virtual_add_edge(0, 1, entropy_args=dict(NONE))))
def modes():
    bs = [np.array(x)-1 for x in ([1,1,1,2,2,2],[1,1,1,2,2,2],[1,1,2,2,2,3],[1,1,1,2,2,3])]
    pm = gt.PartitionModeState(bs, relabel=False, nested=False, converge=False)
    kw = dict(relabel=False) if V4 else {}
    P("pm.lprob.swap.bayes (pinned -10.982313713772)", tryv(lambda: pm.posterior_lprob(np.array([1,1,1,0,0,0]), MLE=False, **kw)))
    P("pm.lprob.swap.mle (pinned -inf)", tryv(lambda: pm.posterior_lprob(np.array([1,1,1,0,0,0]), MLE=True, **kw)))
    P("pm.lprob.unseen (pinned -inf)", tryv(lambda: pm.posterior_lprob(np.array([0,0,0,1,1,5]), MLE=False, **kw)))
def dynamics():
    s_ising = np.array([[1,-1,1,1,-1],[-1,1,1,-1,1],[1,1,-1,1,-1],[-1,-1,1,-1,1]])
    s_iz = s_ising.copy(); s_iz[0,1] = 0; s_iz[2,3] = 0
    s_norm = np.array([[0.4967141530112327,-0.13826430117118466,0.6476885381006925,1.5230298564080254,-0.23415337472333597,-0.23413695694918055,1.5792128155073915,0.7674347291529088],
     [-0.4694743859349521,0.5425600435859647,-0.46341769281246226,-0.46572975357025687,0.24196227156603412,-1.913280244657798,-1.7249178325130328,-0.5622875292409727],
     [-1.0128311203344238,0.3142473325952739,-0.9080240755212109,-1.4123037013352915,1.465648768921554,-0.22577630048653566,0.06752820468792384,-1.4247481862134568],
     [-0.5443827245251827,0.11092258970986608,-1.1509935774223028,0.37569801834567196,-0.600638689918805,-0.2916937497932768,-0.6017066122293969,1.8522781845089378]])
    # R fills byrow with nrow=4 from 40 numbers: 4 x 10; rebuild exactly
    flat = [0.4967141530112327,-0.13826430117118466,0.6476885381006925,1.5230298564080254,-0.23415337472333597,-0.23413695694918055,1.5792128155073915,0.7674347291529088,-0.4694743859349521,0.5425600435859647,
            -0.46341769281246226,-0.46572975357025687,0.24196227156603412,-1.913280244657798,-1.7249178325130328,-0.5622875292409727,-1.0128311203344238,0.3142473325952739,-0.9080240755212109,-1.4123037013352915,
            1.465648768921554,-0.22577630048653566,0.06752820468792384,-1.4247481862134568,-0.5443827245251827,0.11092258970986608,-1.1509935774223028,0.37569801834567196,-0.600638689918805,-0.2916937497932768,
            -0.6017066122293969,1.8522781845089378,-0.013497224737933921,-1.0577109289559004,0.822544912103189,-1.2208436499710222,0.2088635950047554,-1.9596701238797756,-1.3281860488984305,0.19686123586912352]
    s_norm = np.array(flat).reshape(4, 10)
    s_ci = np.tanh(s_norm[:, :5])
    s_epi = np.array([[1,1,2,2,2],[0,1,1,2,2],[0,0,1,1,2],[0,0,0,1,1]])
    s_potts = np.array([[0,1,2,0,1,2],[1,2,0,1,2,0],[2,0,1,2,0,1],[0,2,1,0,2,1]])
    th1 = [0.1,-0.2,0.3,0.0]; th_e = [-2.0,-1.5,-2.5,-1.0]
    th_pn = np.array([[-0.2,0.1],[0.1,-0.3],[-0.1,0.2],[0.0,-0.1]]); th_ln = [-0.2,0.1,-0.1,0.0]
    th_pt = np.array([[0.1,-0.1,0.2],[0.0,0.2,-0.2],[-0.1,0.1,0.0],[0.2,0.0,-0.1]])
    f_pp = np.maximum(np.array([[1.0,0.2,-0.1],[0.2,1.0,0.3],[-0.1,0.3,1.0]]), 0) / 3.5
    def G(directed, w):
        g = mk(4, [(1,2),(2,3),(3,4)], directed); return g, g.new_ep("double", vals=w)
    def thv(g, th):
        th = np.asarray(th, float)
        if th.ndim == 1:
            return [g.new_vp("double", vals=th)]
        return [g.new_vp("double", vals=th[:, j]) for j in range(th.shape[1])]
    b4 = [0,0,1,1]
    specs = [("pi", gt.PseudoIsingBlockState, s_ising, (False, [0.5,-0.3,0.8]), th1, dict(), 26.576890671264938),
             ("piz", gt.PseudoIsingBlockState, s_iz, (False, [0.5,-0.3,0.8]), th1, dict(has_zero=True), 31.354818125662714),
             ("ig", gt.IsingGlauberBlockState, s_ising, (True, [0.5,-0.3,0.8]), th1, dict(), 11.773898998251784),
             ("pci", gt.PseudoCIsingBlockState, s_ci, (False, [0.5,-0.3,0.8]), th1, dict(), 15.971484693063514),
             ("cig", gt.CIsingGlauberBlockState, s_ci, (True, [0.5,-0.3,0.8]), th1, dict(), 12.106584938835596),
             ("ep", gt.EpidemicsBlockState, s_epi, (True, [-0.5,-0.8,-0.3]), th_e, dict(), 2.803574130345813),
             ("pn", gt.PseudoNormalBlockState, s_norm, (False, [0.2,-0.15,0.25]), th_pn, dict(positive=False), 51.082291667536836),
             ("pnp", gt.PseudoNormalBlockState, s_norm, (False, [1.5,-1.2,1.8]), th_pn, dict(positive=True, pslack=1e-6), 63.945008827502143),
             ("ng", gt.NormalGlauberBlockState, s_norm, (True, [0.2,-0.15,0.25]), th_pn, dict(), 50.103361537558385),
             ("ln", gt.LinearNormalBlockState, s_norm, (True, [0.2,-0.15,0.25]), th_ln, dict(), 63.397511540161901),
             ("pp", gt.PseudoPottsBlockState, s_potts, (False, [0.5,-0.3,0.8]), th_pt, dict(f=f_pp), 27.134386666017619)]
    for nm, cls, s, (d, w), th, kw, pin in specs:
        try:
            g, x = G(d, w)
            st = None; errs = []
            tha = np.asarray(th, float); tha = tha.reshape(len(tha), -1)
            for tdform in ("list", "scalar"):
                try:
                    tv = g.new_vp("vector<double>")
                    for v in g.vertices(): tv[v] = tha[int(v)]
                    kk = dict(kw)
                    if nm not in ("pci", "cig", "ep", "pn", "pnp", "ng", "ln", "pp"): kk.update(xdelta=0.01, tdelta=[0.01]*tha.shape[1] if tdform == "list" else 0.01)
                    st = cls(s, g=g, x=x, theta=tv, nested=False, state_args=dict(b=g.new_vp("int64_t", vals=b4)), **kk)
                    break
                except Exception as e: errs.append(str(e)[:160])
            if st is None: print("ERR  ctor", nm, errs); continue
            nt = len(thv(g, th))
            off = dict(sbm=False, xdist=False, tdist=False if not isinstance(st.get_entropy_args().get("tdist", False), list) else [False]*nt, xl1=0.0)
            tl = st.get_entropy_args().get("tl1", 0.0); off["tl1"] = [0.0]*nt if isinstance(tl, list) else 0.0
            vals = dict(nll=tryv(lambda: st.entropy(**off)), nll_none=tryv(lambda: st.entropy(**off, **NONE)), nll_nolat=tryv(lambda: st.entropy(**dict(off, latent_edges=False))), nll_noactive=tryv(lambda: st.entropy(**off, active=False, **NONE)),
                        default=tryv(lambda: st.entropy()), default_none=tryv(lambda: st.entropy(**NONE)))
            # 4.x: with sbm=False the edge-count prior (default "zipf") is added to the dynamics term; rgraphtool's $nll excludes it
            if V4 and isinstance(vals["default"], float): vals["nll_minus_count_prior"] = vals["nll"] - (vals["default"] - vals["default_none"])
            hit = [k for k, v in vals.items() if isinstance(v, float) and abs(v - pin) < 1e-8]
            print(f"{'OK  ' if hit else 'DIFF'} dyn.{nm}.nll pinned={pin:.10f} match={hit} {vals}")
            if nm in ("pi", "ig"):
                on = lambda **k: dict(off, **k)
                tl1 = (lambda v: [v]*nt) if isinstance(off["tl1"], list) else (lambda v: v)
                td = (lambda v: [v]*nt) if isinstance(off["tdist"], list) else (lambda v: v)
                tab = dict(sbm_l1=tryv(lambda: st.entropy(**on(sbm=True, xl1=1.0, tl1=tl1(1.0)))),
                           sbm_l1_none=tryv(lambda: st.entropy(**on(sbm=True, xl1=1.0, tl1=tl1(1.0)), **NONE)),
                           l1=tryv(lambda: st.entropy(**on(xl1=1.0, tl1=tl1(1.0)))), xl1=tryv(lambda: st.entropy(**on(xl1=1.0))), tl1=tryv(lambda: st.entropy(**on(tl1=tl1(1.0)))),
                           qd=tryv(lambda: st.entropy(**on(xdist=True, tdist=td(True), xl1=1.0, tl1=tl1(1.0)))), xqd=tryv(lambda: st.entropy(**on(xdist=True, xl1=1.0))), tqd=tryv(lambda: st.entropy(**on(tdist=td(True), tl1=tl1(1.0)))))
                print(f"VAL dyn.{nm}.priors {tab}")
        except Exception as e:
            print("ERR ", nm, type(e).__name__, str(e)[:200])
def closure():
    g = mk(5, [(1,2),(2,3),(3,4),(4,5),(1,3),(3,5),(1,5)], False)
    for L in (1, 2):
        for nest in (False, True):
            try:
                kw = dict(b=[np.array([0,0,1,1,1]), np.array([0,0])]) if nest else dict(b=g.new_vp("int64_t", vals=[0,0,1,1,1]))
                st = gt.LatentClosureBlockState(g, L=L, nested=nest, **kw)
                P(f"closure.L{L}.nest{int(nest)}.default", tryv(lambda: st.entropy()))
                P(f"closure.L{L}.nest{int(nest)}.none", tryv(lambda: st.entropy(**NONE)))
                P(f"closure.L{L}.nest{int(nest)}.nosbm", tryv(lambda: st.entropy(sbm=False, **NONE)))
            except Exception as e: print("ERR  closure", L, nest, str(e)[:200])
def topo_diff():
    rs = np.random.RandomState(7)
    for d in (False, True):
        n = 40; e = np.column_stack([rs.randint(0, n, 150), rs.randint(0, n, 150)])
        g = gt.Graph(directed=d); g.add_vertex(n); g.add_edge_list(e)
        w = g.new_ep("double", vals=rs.uniform(0.5, 2.0, 150))
        k = f"d{int(d)}"
        def arr(key, f):
            try:
                v = f(); v = np.asarray(v.a if hasattr(v, "a") else v, float)
                print(f"VAL topo.{k}.{key} n={v.size} sum={np.nansum(v[np.isfinite(v)]):.10f} sq={np.nansum(v[np.isfinite(v)]**2):.10f} ninf={int((~np.isfinite(v)).sum())}")
            except Exception as ex: print(f"ERR topo.{k}.{key} {str(ex)[:100]}")
        arr("pagerank", lambda: gt.pagerank(g, epsilon=1e-13)); arr("pagerank.w", lambda: gt.pagerank(g, weight=w, epsilon=1e-13))
        arr("betw.v", lambda: gt.betweenness(g)[0]); arr("betw.e", lambda: gt.betweenness(g)[1]); arr("betw.w", lambda: gt.betweenness(g, weight=w)[0])
        arr("closeness", lambda: gt.closeness(g)); arr("closeness.harm", lambda: gt.closeness(g, harmonic=True)); arr("closeness.w", lambda: gt.closeness(g, weight=w))
        arr("eigenvector", lambda: gt.eigenvector(g, epsilon=1e-13)[1]); arr("katz", lambda: gt.katz(g, alpha=0.01, epsilon=1e-13)); arr("hits.a", lambda: gt.hits(g, epsilon=1e-13)[1])
        arr("local_clust", lambda: gt.local_clustering(g)); arr("global_clust", lambda: gt.global_clustering(g))
        arr("kcore", lambda: gt.kcore_decomposition(g)); arr("comp", lambda: gt.label_components(g)[0]); arr("comp.hist", lambda: gt.label_components(g)[1])
        arr("bicomp.n", lambda: [len(set(gt.label_biconnected_components(g)[0].a))]); arr("bicomp.art", lambda: gt.label_biconnected_components(g)[1])
        arr("assort.deg", lambda: gt.scalar_assortativity(g, "total")); arr("assort.cat", lambda: gt.assortativity(g, g.new_vp("int", vals=np.arange(n) % 3)))
        arr("dist", lambda: gt.shortest_distance(g).get_2d_array(range(n)) if not V4 else gt.shortest_distance(g).get_2d_array()); arr("dist.w", lambda: gt.shortest_distance(g, weights=w, source=g.vertex(0)))
        arr("pseudo_diam", lambda: [gt.pseudo_diameter(g)[0]])
        b = g.new_vp("int", vals=np.arange(n) % 4)
        arr("modularity", lambda: [gt.modularity(g, b)]); arr("modularity.w", lambda: [gt.modularity(g, b, weight=w, gamma=1.5)])
        if d: arr("is_dag", lambda: [gt.is_DAG(g)])
for f in (uncertain_none, modes, dynamics, closure, topo_diff): section(f)
print("VERSION", VER)
