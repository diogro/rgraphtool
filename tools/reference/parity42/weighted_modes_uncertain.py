import sys, warnings, traceback, itertools
warnings.filterwarnings("ignore")
import numpy as np
import graph_tool.all as gt
import graph_tool
VER = graph_tool.__version__.split()[0]
FX = sys.argv[1]
nbad = 0
def chk(key, val, pin, tol=1e-9):
    global nbad
    val = float(val)
    ok = abs(val - pin) <= tol * max(1, abs(pin)) or (val == pin)
    nbad += (not ok)
    print(f"{'OK  ' if ok else 'DIFF'} {key} got={val:.12f} pinned={pin:.12f} d={val-pin:.3e}")
def cand(key, pin, tol=1e-9, **vals):
    """several candidate ways of computing a pinned value: report which matches"""
    global nbad
    hit = [k for k, v in vals.items() if v is not None and abs(v - pin) <= tol * max(1, abs(pin))]
    nbad += (not hit)
    print(f"{'OK  ' if hit else 'DIFF'} {key} pinned={pin:.12f} match={hit} " + " ".join(f"{k}={v:.12f}" for k, v in vals.items() if v is not None))
def tryv(f):
    try: return float(f())
    except Exception as e: return None
def section(f):
    print(f"## {f.__name__}")
    try: f()
    except Exception as e:
        print(f"ERR  {f.__name__}: {type(e).__name__}: {e}")
        traceback.print_exc(limit=3, file=sys.stdout)
def mk(n, edges, directed):
    g = gt.Graph(directed=directed); g.add_vertex(n)
    g.add_edge_list([(s-1, t-1) for s, t in edges])
    return g
def vp(g, b): return g.new_vp("int64_t", vals=np.asarray(b) - 1)

def weighted():
    edges = [(1,2),(1,2),(1,3),(1,1),(2,3),(3,4),(3,4),(4,5),(4,6),(5,6),(5,5)]
    b = [1,1,2,2,3,3]; bs = [np.array(b)-1, np.array([0,0,1]), np.array([0,0])]
    W = dict(exp=[1.2,2.5,0.7,3.1,1.5,0.9,2.1,0.4,1.8,0.5,2.2], norm=[-1.2,2.5,0.7,3.1,-0.5,0.9,1.4,-2.1,0.3,1.1,-0.8],
             geom=[0,2,1,4,0,3,2,1,5,1,0], pois=[1,3,0,5,2,1,4,2,0,3,1], bin=[1,3,0,4,2,1,3,2,0,4,1])
    T = dict(exp="real-exponential", norm="real-normal", geom="discrete-geometric", pois="discrete-poisson", bin="discrete-binomial")
    ref = """F exp m 42.246464181403 34.115263524035 47.593708181195
F exp b 45.853025273659 45.853025273659 59.331469930818
F norm m 39.484382256956 34.900089839281 47.793092595705
F norm b 49.790091657028 49.790091657028 62.683094413453
F geom m 44.850692737620 35.761955187403 49.860220699482
F geom b 49.662394956152 49.662394956152 63.760660468232
F pois m 46.598368680310 36.985902101491 51.877039363446
F pois b 54.283125516778 54.283125516778 69.174262778733
F bin m 47.379022163628 37.933609669472 52.494789375827
F bin b 49.287457336279 49.287457336279 63.848637042633
T exp m 47.533264990623 39.402064333254 52.774013914531
T exp b 51.139826082878 51.139826082878 64.511775664155
T norm m 44.771183066175 40.186890648500 52.973398329042
T norm b 55.076892466248 55.076892466248 67.863400146789
T geom m 50.137493546839 41.048755996622 55.040526432819
T geom b 54.949195765371 54.949195765371 68.940966201568
T pois m 51.885169489529 42.272702910710 57.057345096782
T pois b 59.569926325997 59.569926325997 74.354568512070
T bin m 52.665822972847 43.220410478691 57.675095109164
T bin b 54.574258145498 54.574258145498 69.028942775970"""
    def states(g, recs, types, params):
        def ep(w, t): return g.new_ep("double" if t.startswith("real") else "int", vals=w)
        out = {}
        for nm, cls in (("W", lambda **k: gt.WeightedBlockState(g, **{("rec" if kk == "recs" else kk): v for kk, v in k.items()})), ("B", lambda **k: gt.BlockState(g, **k))):
            try: out[nm] = cls(b=vp(g, b), recs=[ep(w, t) for w, t in zip(recs, types)], rec_types=types, rec_params=params, deg_corr=True)
            except Exception as e: out[nm] = None; print("   flat ctor", nm, "ERR", str(e)[:150])
        try: out["N"] = gt.NestedBlockState(g, bs=bs, base_state=gt.WeightedBlockState, base_state_args=dict(rec=[ep(w, t) for w, t in zip(recs, types)], rec_types=types, rec_params=params, deg_corr=True))
        except Exception as e: out["N"] = None; print("   nest ctor ERR", str(e)[:150])
        return out
    for line in ref.splitlines():
        d, t, m, flat, nodl, nest = line.split(); flat, nodl, nest = map(float, (flat, nodl, nest))
        g = mk(6, edges, d == "T"); k = f"weighted.{d}.{t}.{m}"
        st = states(g, [W[t]], [T[t]], ["microcanonical"] if m == "m" else [{}])
        cand(k + ".flat", flat, W=tryv(lambda: st["W"].entropy()), B=tryv(lambda: st["B"].entropy()))
        cand(k + ".nodl", nodl, W=tryv(lambda: st["W"].entropy(rec_dl=False)), B=tryv(lambda: st["B"].entropy(rec_dl=False)), Bn=tryv(lambda: st["B"].entropy(recs_dl=False)))
        cand(k + ".nest", nest, N=tryv(lambda: st["N"].entropy()))
    for d, flat, nest in ((False, 58.776964239442, 68.124046786482), (True, 64.063765048661, 73.304352519818)):
        g = mk(6, edges, d); st = states(g, [W["norm"], W["pois"]], [T["norm"], T["pois"]], [{}, {}])
        st2 = states(g, [W["norm"], W["pois"]], [T["norm"], T["pois"]], ["microcanonical"]*2)
        cand(f"weighted.multi.d{int(d)}.flat", flat, W=tryv(lambda: st["W"].entropy()), B=tryv(lambda: st["B"].entropy()), Wm=tryv(lambda: st2["W"].entropy()), Bm=tryv(lambda: st2["B"].entropy()))
        cand(f"weighted.multi.d{int(d)}.nest", nest, N=tryv(lambda: st["N"].entropy()), Nm=tryv(lambda: st2["N"].entropy()))

def logq_fixture():
    e = np.loadtxt(f"{FX}/logq_parity_e.csv", delimiter=",", dtype=int); w = np.loadtxt(f"{FX}/logq_parity_w.csv"); b = np.loadtxt(f"{FX}/logq_parity_b.csv", dtype=int)
    g = gt.Graph(directed=False); g.add_vertex(len(b)); g.add_edge_list(e)
    bv = lambda: g.new_vp("int64_t", vals=b)
    for kind, rw, rl, rp in (("distributed", 14524.5470885429, 11937.905908, 11937.946714), ("uniform", 14706.9295788729, 12120.288398, 12120.329204)):
        ew = g.new_ep("double", vals=w)
        for p in ("microcanonical",):
            cand(f"logqfx.weighted.{kind}.{'m' if p else 'b'}", rw, tol=1e-8,
                 B=tryv(lambda: gt.WeightedBlockState(g, b=bv(), rec=[ew], rec_types=["real-exponential"], rec_params=[p], deg_corr=True).entropy(degree_dl_kind=kind)))
        ec = g.new_ep("int", val=1)
        cand(f"logqfx.layered.{kind}", rl, tol=1e-6, **{f"ind{int(i)}": tryv(lambda: gt.LayeredBlockState(g, ec=ec, independent=i, b=bv(), deg_corr=True).entropy(degree_dl_kind=kind)) for i in (True, False)})
        chk(f"logqfx.pp.{kind}", gt.PPBlockState(g, b=bv()).entropy(degree_dl_kind=kind), rp, tol=1e-6)

# graph-tool 4.x relabels the partition by default in posterior_lprob(); rgraphtool has align = FALSE
NOREL = dict(relabel=False) if graph_tool.__version__.startswith("4") else {}
def modes():
    chk("pov.norm", gt.partition_overlap([0,0,0,1,1,1], [2,2,1,1,1,0], norm=True), 4/6)
    chk("pov.raw", gt.partition_overlap([0,0,0,1,1,1], [2,2,1,1,1,0], norm=False), 4)
    print("   align", list(gt.align_partition_labels(np.array([2,2,1,1,1,0]), np.array([0,0,0,1,1,1]))), "pinned(0-based) [0,0,1,1,1,2]")
    nx = [np.array([0,0,0,1,1,1]), np.array([0,1]), np.array([0,0])]; ny = [np.array([1,1,0,0,0,2]), np.array([1,0,1]), np.array([0,0])]
    chk("npov.norm", gt.nested_partition_overlap(nx, ny, norm=True), 0.625); chk("npov.raw", gt.nested_partition_overlap(nx, ny, norm=False), 8)
    bs = [np.array(x)-1 for x in ([1,1,1,2,2,2],[1,1,1,2,2,2],[1,1,2,2,2,3],[1,1,1,2,2,3])]
    pm = gt.PartitionModeState(bs, relabel=False, nested=False, converge=False)
    cand("pm.entropy", 21.21811450618926, ent=tryv(lambda: pm.entropy()), _ent=tryv(lambda: pm._entropy()), base=tryv(lambda: pm._base.entropy()))
    chk("pm.pent.mle", pm.posterior_entropy(MLE=True), 1.2554823251787535); chk("pm.pent.bayes", pm.posterior_entropy(MLE=False), 5.145188924861863)
    chk("pm.pcv.mle", pm.posterior_cdev(MLE=True), 0.125); chk("pm.pcv.bayes", pm.posterior_cdev(MLE=False), 5/14)
    for key, bb, mle, pin in (("a", [1,1,1,2,2,2], True, -0.9808292530117261), ("a", [1,1,1,2,2,2], False, -2.752802594807478),
                              ("b", [1,1,2,2,2,3], True, -2.0794415416798357), ("b", [1,1,2,2,2,3], False, -3.4459497753674233),
                              ("swap", [2,2,2,1,1,1], False, -10.982313713771935)):
        chk(f"pm.lprob.{key}.mle{int(mle)}", pm.posterior_lprob(np.array(bb)-1, MLE=mle, **NOREL), pin)
    print("   pm.lprob.swap.mle", pm.posterior_lprob(np.array([1,1,1,0,0,0]), MLE=True, **NOREL), "pinned -inf;  unseen:", pm.posterior_lprob(np.array([0,0,0,1,1,5]), MLE=True, **NOREL), pm.posterior_lprob(np.array([0,0,0,1,1,5]), MLE=False, **NOREL), "pinned -inf -inf")
    mc = gt.ModeClusterState(bs, b=np.array([0,0,1,1]), relabel=False, nested=False)
    chk("mc.entropy", mc.entropy(), 25.895562785409098)
    bs2 = [np.array(x)-1 for x in ([1,1,1,2,2,2],[1,1,1,2,2,2],[1,1,1,2,2,2],[1,2,1,2,1,2],[1,2,1,2,1,2])]
    mc2 = gt.ModeClusterState(bs2, b=np.array([0,0,0,1,1]), relabel=False)
    chk("mc2.pent.mle", mc2.posterior_entropy(MLE=True), 0.6730116670092565); chk("mc2.pent.bayes", mc2.posterior_entropy(MLE=False), 3.824064738831873)
    chk("mc2.lprob.r0.mle", mc2.posterior_lprob(0, np.array([0,0,0,1,1,1]), MLE=True, **NOREL), np.log(3/5))
    chk("mc2.lprob.r0.bayes", mc2.posterior_lprob(0, np.array([0,0,0,1,1,1]), MLE=False, **NOREL), -1.84968693, tol=1e-6)
    chk("mc2.lprob.r1.mle", mc2.posterior_lprob(1, np.array([0,1,0,1,0,1]), MLE=True, **NOREL), np.log(2/5))
    chk("mc2.lprob.r1.bayes", mc2.posterior_lprob(1, np.array([0,1,0,1,0,1]), MLE=False, **NOREL), -2.64238317, tol=1e-6)
    bs3 = [np.array(x)-1 for x in ([1,1,1,2,2,2],[1,1,2,2,2,2],[1,1,1,2,2,2],[1,2,1,2,1,2],[1,2,1,2,1,1])]
    chk("mc3.pent.mle", gt.ModeClusterState(bs3, b=np.array([0,0,0,1,1]), relabel=False).posterior_entropy(MLE=True), 1.3321790402101223)
    pmn = gt.PartitionModeState([nx, ny], relabel=True, nested=True, converge=True)
    cand("pmn.entropy", 18.610741872840492, ent=tryv(lambda: pmn.entropy()), _ent=tryv(lambda: pmn._entropy()), base=tryv(lambda: pmn._base.entropy())); chk("pmn.pcv", pmn.posterior_cdev(MLE=True), 1/6); chk("pmn.pent", pmn.posterior_entropy(MLE=True), np.log(4))
    nbs = [[np.array([0,0,0,1,1,1]), np.array([0,0])], [np.array([0,0,0,1,1,1]), np.array([0,1]), np.array([0,0])], [np.array([0,0,1,1,1,1]), np.array([0,0])]]
    npm = gt.PartitionModeState(nbs, nested=True, relabel=False, converge=False)
    chk("npm.pent.mle", npm.posterior_entropy(MLE=True), 1.273028336589626); chk("npm.pent.bayes", npm.posterior_entropy(MLE=False), 4.34843787524764)
    for i, mle, pin in ((0, True, -0.810930216216), (0, False, -2.360512555417), (1, True, -1.504077396776), (1, False, -2.765977663525)):
        chk(f"npm.lprob.{i}.mle{int(mle)}", npm.posterior_lprob(nbs[i], MLE=mle, **NOREL), pin)

def m10(directed):
    g = mk(7, [(1,2),(2,3),(3,1),(4,5),(5,6),(6,4),(3,4)], directed)
    return g, g.new_ep("int", vals=[3,3,2,4,3,2,1]), g.new_ep("int", vals=[3,2,2,4,3,1,1]), g.new_ep("double", vals=[0.95,0.85,0.90,0.99,0.80,0.70,0.40])
B7 = [1,1,1,2,2,2,3]; BS7 = [np.array(B7)-1, np.array([0,0,1]), np.array([0,0])]
def sargs(g, nest, dc=True):
    return dict(nested=nest, state_args=(dict(bs=BS7, base_state_args=dict(deg_corr=dc)) if nest and VER < "4" else dict(bs=BS7, state_args=dict(deg_corr=dc)) if nest else dict(b=vp(g, B7), deg_corr=dc)))
def mkstate(cls, g, nest, dc=True, **kw):
    last = None
    for sa in ((dict(bs=BS7, base_state_args=dict(deg_corr=dc)), dict(bs=BS7, state_args=dict(deg_corr=dc)), dict(bs=BS7, deg_corr=dc)) if nest else (dict(b=vp(g, B7), deg_corr=dc),)):
        try: return cls(g, nested=nest, state_args=sa, **kw)
        except Exception as e: last = e
    raise last
# graph-tool >= 4.2 adds a prior for the number of edges to the reconstruction states by default
# ("zipf" or "uniform"); rgraphtool keeps the 3.9 model, so the prior is switched off here, and the
# former density=True is spelled edge_count_dl="poisson" (see README.md).
V4 = VER.startswith("4")
NONE = dict(edge_count_dl="none") if V4 else {}
DENS = dict(edge_count_dl="poisson", aE=2.0) if V4 else dict(density=True, aE=2.0)
def ent_cands(st, **extra):
    return dict(tot=tryv(lambda: st.entropy(**NONE)), nosbm=tryv(lambda: st.entropy(sbm=False, **NONE)), nolat=tryv(lambda: st.entropy(latent_edges=False, **NONE)),
                dens=tryv(lambda: st.entropy(sbm=False, **DENS)), dens_nolat=tryv(lambda: st.entropy(sbm=False, latent_edges=False, **DENS)),
                # in 4.x the Poisson prior is a term of the block state, dropped with sbm=False: add it back
                dens4=tryv(lambda: st.entropy(sbm=False, **NONE) + st.entropy(**DENS) - st.entropy(**NONE)) if V4 else None)
def eprob(st, u, v):
    return tryv(lambda: st.get_edge_prob(u, v, entropy_args=dict(NONE)))
def measured():
    cases = [(0,0,1,0,34.16353426089133,8.585449395995033,14.258580493140830,None,None),(0,0,1,1,31.513476075032976,5.935391210136675,None,None,None),
             (0,0,0,0,32.49378358011404,8.585449395995033,14.258580493140830,None,None),(0,1,1,0,38.23952968444524,8.585449395995033,14.258580493140830,-5.165322408106305,-1.652901361179718),
             (0,1,1,1,35.58947149858688,5.935391210136675,None,None,None),(1,0,1,0,40.11297374961078,9.611012680325507,15.284143777471304,None,None),
             (1,0,0,1,38.25187257010828,8.0897095744138,None,None,None),(1,1,1,0,44.50196905360076,9.611012680325507,15.284143777471304,-5.168320151366225,-1.1691886326738952)]
    for d, nest, dc, fix, tot, meas, dens, e03, e23 in cases:
        g, n, x, q = m10(bool(d)); k = f"measured.d{d}.nest{nest}.dc{dc}.fix{fix}"
        kw = dict(lp=np.log(0.1), lq=np.log(0.05)) if fix else dict(fn_params=dict(alpha=1.5, beta=2.5), fp_params=dict(mu=1.2, nu=3.0))
        st = mkstate(gt.MeasuredBlockState, g, bool(nest), bool(dc), n=n, x=x, n_default=2, x_default=0, self_loops=False, **kw)
        c = ent_cands(st)
        cand(k + ".tot", tot, **c); cand(k + ".meas", meas, **c)
        if dens is not None: cand(k + ".dens", dens, **c)
        if e03 is not None:
            cand(k + ".ep03", e03, p=eprob(st, 0, 3)); cand(k + ".ep23", e23, p=eprob(st, 2, 3))
def mixed():
    for d, nest, tot, meas, e03, e23 in ((0,0,34.54606084884234,8.967975983946037,None,None),(0,1,38.62205627239624,8.967975983946037,-5.237708946771244,-2.386029349916799),
                                         (1,0,43.32559557918139,12.823634509896113,None,None),(1,1,47.71459088317137,12.823634509896113,-5.19448249990979,-2.561542487253084)):
        g, n, x, q = m10(bool(d)); k = f"mixed.d{d}.nest{nest}"
        st = mkstate(gt.MixedMeasuredBlockState, g, bool(nest), n=n, x=x, n_default=2, x_default=0, fn_params=dict(alpha=1.5, beta=10.0), fp_params=dict(mu=1.2, nu=12.0))
        c = ent_cands(st); cand(k + ".tot", tot, **c); cand(k + ".meas", meas, **c)
        if e03 is not None: cand(k + ".ep03", e03, p=eprob(st, 0, 3)); cand(k + ".ep23", e23, p=eprob(st, 2, 3))
def uncertain():
    for d, nest, tot, meas, e23 in ((0,0,14.17377970375718,-11.40430516113912,None),(0,1,18.249775127311086,-11.40430516113912,-4.0243353357305445),
                                    (1,0,14.065068311229673,-16.436892758055603,None),(1,1,18.45406361521965,-16.436892758055603,-3.4409041758322094)):
        g, n, x, q = m10(bool(d)); k = f"uncertain.d{d}.nest{nest}"
        st = mkstate(gt.UncertainBlockState, g, bool(nest), q=q, q_default=0.02)
        c = ent_cands(st); cand(k + ".tot", tot, **c); cand(k + ".meas", meas, **c)
        if e23 is not None: cand(k + ".ep23", e23, p=eprob(st, 2, 3))
def latent_multi():
    for d, nest, tot, dS in ((0,0,25.5780848648963,None),(0,1,29.654080288450206,0.44628710262842075),(1,0,30.501961069285276,None),(1,1,34.89095637327525,3.1626361065453246)):
        g, n, x, q = m10(bool(d)); k = f"latmulti.d{d}.nest{nest}"
        st = mkstate(gt.LatentMultigraphBlockState, g, bool(nest))
        cand(k + ".tot", tot, **ent_cands(st))
        if dS is not None:
            S0 = st.entropy()
            def f():
                e = st.u.edge(0, 1); w = st.eweight[e]; st.eweight[e] = w + 1
                return 0
            cand(k + ".dS01", dS, a=tryv(lambda: st.virtual_add_edge(0, 1, entropy_args=dict(NONE))))
            print("   0-3 add:", tryv(lambda: st.virtual_add_edge(0, 3)))
    for d, pins in ((False, {(0,1):1.1789473135222492,(2,3):2.2673460919712456,(0,0):0.169400098785355,(2,2):0.9711263251744332,(6,6):0.0}),
                    (True, {(0,1):1.07476892459312,(2,3):1.7410491496063065,(0,0):0.17217665316112074,(2,2):0.5791056002597941,(6,6):0.0})):
        g = m10(d)[0]
        for kw in (dict(epsilon=1e-13), dict(epsilon=1e-13, max_niter=100000)):
            try:
                u, w = gt.latent_multigraph(g, **kw)
                for (s, t), pin in pins.items():
                    e = u.edge(s, t)
                    chk(f"latent_em.d{int(d)}.{s}{t}.{'niter' if 'max_niter' in kw else 'default'}", w[e] if e is not None else 0.0, pin, tol=1e-9)
            except Exception as ex: print("ERR  latent_em", kw, ex)
def closure():
    g = mk(5, [(1,2),(2,3),(3,4),(4,5),(1,3),(3,5),(1,5)], False)
    b5 = [1,1,2,2,2]
    # the R state fixes gen/ex: edges 1-3, 3-5 are closures of layer 1 (egos 2, 4), edge 1-5 of layer 2 (ego 3)
    print("   closure: requires constructing layered closure state; see p3")
def gtio():
    for d in (True, False):
        g = mk(4, [(1,2),(2,3),(2,3),(3,3),(3,1)], d)
        g.gp["title"] = g.new_gp("string", "fixture"); g.gp["count"] = g.new_gp("int", 42); g.gp["score"] = g.new_gp("double", 3.14159)
        g.vp["name"] = g.new_vp("string", vals=["v1","v2","v3","v4"]); g.vp["val"] = g.new_vp("double", vals=[1.5,2.5,3.5,4.5])
        g.vp["i64"] = g.new_vp("int64_t", vals=[1,2,3,4]); g.vp["s16"] = g.new_vp("int16_t", vals=[-10,0,10,20])
        vi = g.new_vp("vector<int>"); 
        for v, x in zip(g.vertices(), ([1,2],[3],[],[4,5,6])): vi[v] = x
        g.vp["vint"] = vi
        g.ep["weight"] = g.new_ep("double", vals=[1.1,2.2,3.3,4.4,5.5]); g.ep["label"] = g.new_ep("string", vals=["e01","e12a","e12b","e22","e20"])
        fn = f"{sys.argv[2]}/gt{VER.replace('.','')}_{'directed' if d else 'undirected'}.gt"
        g.save(fn); print("   wrote", fn, open(fn, "rb").read(16))
    for f in ("gt39_directed.gt", "gt39_undirected.gt.gz"):
        try:
            g = gt.load_graph(f"{FX}/{f}"); print("   read", f, g.num_vertices(), g.num_edges(), sorted(g.vp.keys()))
        except Exception as e: print("ERR  read", f, e)
for f in (weighted, logq_fixture, modes, measured, mixed, uncertain, latent_multi, gtio): section(f)
print(f"VERSION {VER} nDIFF {nbad}")
