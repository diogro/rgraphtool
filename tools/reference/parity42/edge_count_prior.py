"""The priors for the number of edges (entropy argument edge_count_dl) on a measured network.
Compare with `Rscript edge_count_prior.R [lib]`: the two outputs must be identical.
graph-tool counts the vertex pairs with self-loops unless edge_count_self_loops=False; rgraphtool
takes this from the state."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, graph_tool.all as gt
B7 = [1,1,1,2,2,2,3]; BS7 = [np.array(B7)-1, np.array([0,0,1]), np.array([0,0])]
for d in (False, True):
    for nest in (False, True):
        g = gt.Graph(directed=d); g.add_vertex(7)
        g.add_edge_list([(s-1, t-1) for s, t in [(1,2),(2,3),(3,1),(4,5),(5,6),(6,4),(3,4)]])
        n = g.new_ep("int", vals=[3,3,2,4,3,2,1]); x = g.new_ep("int", vals=[3,2,2,4,3,1,1])
        sa = dict(bs=BS7, state_args=dict(deg_corr=True)) if nest else dict(b=g.new_vp("int64_t", vals=np.array(B7)-1), deg_corr=True)
        st = gt.MeasuredBlockState(g, n=n, x=x, n_default=2, x_default=0, self_loops=False, nested=nest, state_args=sa,
                                   fn_params=dict(alpha=1.5, beta=2.5), fp_params=dict(mu=1.2, nu=3.0))
        for kind in ("none", "uniform", "zipf", "log_star", "poisson", "geometric"):
            ea = dict(edge_count_dl=kind, edge_count_self_loops=False, aE=2.5)
            print(f"d={int(d)} nest={int(nest)} {kind.replace('_', '-')} S={st.entropy(**ea):.9f} "
                  f"p03={st.get_edge_prob(0, 3, entropy_args=ea):.9f} p23={st.get_edge_prob(2, 3, entropy_args=ea):.9f}")
