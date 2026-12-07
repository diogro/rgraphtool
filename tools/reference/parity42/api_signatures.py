import inspect, warnings
warnings.filterwarnings("ignore")
import graph_tool.all as gt
import graph_tool.inference as gi
names = sorted(n for n in dir(gi) if not n.startswith("_"))
print("NAMES", " ".join(names))
for n in names:
    o = getattr(gi, n)
    if inspect.isclass(o):
        for m in ("__init__", "entropy"):
            f = getattr(o, m, None)
            if f is None: continue
            try: print(f"{n}.{m}{inspect.signature(f)}")
            except Exception as e: print(n, m, "ERR", e)
    elif callable(o):
        try: print(f"{n}{inspect.signature(o)}")
        except Exception as e: print(n, "ERR", e)
