"""Reference values of graph-tool 4.2's partition comparison functions, for
tests/testthat/test-partition-distances.R.

    pixi run python partition_distances.py ../../../tests/testthat/fixtures/partition_distances_gt42.txt

The fixture is plain text. Each case is a line `case <name>`, followed by the
partitions (`x`, `y`: 0-based labels) and one line `val <measure> <value>` per
measure and option. The cases of the overlap centre hold the partitions as
`b` lines (nested: `b <partition> <level>`), the centre as `c` lines and the
uncertainty as `val r`. The contingency graph case holds one `edge` line per
edge: label in x, label in y, count.
"""
import sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
import graph_tool.all as gt

out = open(sys.argv[1], "w") if len(sys.argv) > 1 else sys.stdout
rng = np.random.default_rng(42)

def put(*a):
    print(*a, file=out)

def ints(v):
    return " ".join(str(int(i)) for i in v)

def val(name, f):
    try:
        v = f()
    except Exception as e:  # recorded, so that the tests know graph-tool fails here
        put("val", name, "error")
        return
    put("val", name, repr(float(v)))

def measures(name, x, y):
    x = np.asarray(x, dtype="int64"); y = np.asarray(y, dtype="int64")
    put("case", name)
    put("x", ints(x)); put("y", ints(y))
    val("vi", lambda: gt.variation_information(x, y))
    val("vi_norm", lambda: gt.variation_information(x, y, norm=True))
    val("mi", lambda: gt.mutual_information(x, y))
    val("mi_norm", lambda: gt.mutual_information(x, y, norm=True))
    for m in ("min", "max", "arithmetic", "geometric"):
        val("ami_" + m, lambda: gt.mutual_information(x, y, adjusted=True, avg_method=m))
    val("rmi", lambda: gt.reduced_mutual_information(x, y))
    val("rmi_asymmetric", lambda: gt.reduced_mutual_information(x, y, norm=True, norm_method="asymmetric"))
    val("rmi_symmetric", lambda: gt.reduced_mutual_information(x, y, norm=True, norm_method="symmetric"))
    val("ri", lambda: gt.rand_index(x, y))
    val("ari", lambda: gt.rand_index(x, y, adjusted=True))
    val("sj", lambda: gt.split_join_distance(x, y))

def noisy(x, frac, B):
    y = x.copy()
    k = rng.random(len(x)) < frac
    y[k] = rng.integers(0, B, k.sum())
    return y

# random and correlated partitions of several sizes and group counts
for N, Bx, By in ((50, 3, 5), (200, 10, 10), (1000, 10, 10), (2000, 50, 7), (1500, 300, 300)):
    x = rng.integers(0, Bx, N); y = rng.integers(0, By, N)
    measures(f"random_N{N}_B{Bx}_{By}", x, y)
    measures(f"noisy_N{N}_B{Bx}", x, noisy(x, 0.2, Bx))

x = rng.integers(0, 8, 300)
measures("identical", x, x.copy())
measures("permuted_labels", x, rng.permutation(8)[x])
measures("labels_with_gaps", x * 1000 + 7, rng.integers(0, 5, 300) * 37 + 100)
measures("skewed_sizes", np.repeat(np.arange(6), [150, 80, 40, 20, 8, 2]), rng.integers(0, 4, 300))
measures("refinement", x, x // 2)
measures("one_group_vs_random", np.zeros(300), x)
measures("random_vs_one_group", x, np.zeros(300))
measures("one_group_both", np.zeros(300), np.zeros(300))
measures("singletons_vs_random", np.arange(300), x)
measures("singletons_both", np.arange(300), rng.permutation(300))
measures("singletons_vs_one_group", np.arange(300), np.zeros(300))
measures("two_items_same", [0, 0], [3, 3])
measures("two_items_split", [0, 0], [0, 1])
measures("two_items_apart", [0, 1], [1, 0])
measures("one_item", [0], [5])
measures("empty", [], [])

# contingency graph
x = rng.integers(0, 4, 60) * 3; y = rng.integers(0, 5, 60) + 10
g = gt.contingency_graph(x, y)
put("case", "contingency"); put("x", ints(x)); put("y", ints(y))
for e in g.edges():
    s, t = (e.source(), e.target())
    if g.vp.partition[s]:
        s, t = t, s
    put("edge", g.vp.label[s], g.vp.label[t], g.ep.mrs[e])

# overlap centre of flat partitions
def flat_center(name, bs, init=None):
    bs = np.asarray(bs, dtype="int64")
    put("case", name)
    for b in bs:
        put("b", ints(b))
    if init is not None:
        put("init", ints(init))
    c, r = gt.partition_overlap_center(bs.copy(), init=init)
    put("c", ints(c)); put("val", "r", repr(float(r)))

x = np.array([5, 5, 2, 0, 1, 0, 1, 0, 0, 0, 0])
bs = []
for m in range(100):
    y = x.copy(); y[rng.integers(len(y))] = rng.integers(5); bs.append(y)
flat_center("center_small", bs)
x = np.repeat(np.arange(6), 40)
bs = [rng.permutation(6)[noisy(x, 0.15, 6)] for m in range(30)]
flat_center("center_planted", bs)
flat_center("center_planted_init", bs, init=bs[0])
flat_center("center_single", [x])

# overlap centre of nested partitions
def nested_center(name, bs):
    put("case", name)
    for m, b in enumerate(bs):
        for l, bl in enumerate(b):
            put("b", m, l, ints(bl))
    c, r = gt.nested_partition_overlap_center(bs)
    for l, cl in enumerate(c):
        put("c", l, ints(cl))
    put("val", "r", repr(float(r)))

x = [np.array([5, 5, 2, 0, 1, 0, 1, 0, 0, 0, 0]), np.array([0, 1, 0, 1, 1, 1])]
bs = []
for m in range(100):
    y = [xl.copy() for xl in x]
    y[0][rng.integers(len(y[0]))] = rng.integers(5)
    y[1][rng.integers(len(y[1]))] = rng.integers(2)
    bs.append(y)
nested_center("nested_center_small", bs)
x0 = np.repeat(np.arange(6), 30); x1 = np.array([0, 0, 1, 1, 2, 2]); x2 = np.array([0, 0, 1])
bs = []
for m in range(25):
    p = rng.permutation(6)
    b0 = p[noisy(x0, 0.1, 6)]
    b1 = np.empty(6, dtype="int64"); b1[p] = x1
    q = rng.permutation(3); b1 = q[b1]
    b2 = np.empty(3, dtype="int64"); b2[q] = x2
    bs.append([b0, b1, b2])
nested_center("nested_center_planted", bs)
