"""F (right-movers), v_min, v_max and the minimum pair-sum chord as functions of the field exponent e
(u = 10^-e |T00|, chi = beta u) for one n.  Usage: python3 scan_e.py n beta e1,e2,...  -> data/scan_n{n}_{beta}.json"""
import sys, json, time, itertools
import mpmath as mp
from chiral_members import fermi, HERE

n = int(sys.argv[1]); beta = sys.argv[2]
es = [int(x) for x in sys.argv[3].split(",")]
out = []
for e in es:
    t0 = time.time()
    d = fermi(n, e, beta)
    ks = [mp.mpf(x) for x in d["k_str"]]
    P = len(ks)
    S = [(ks[i] + ks[j], (i, j)) for i, j in itertools.combinations_with_replacement(range(P), 2)]
    ch = lambda x: abs(2 * mp.sin(x / 2))
    c_all = min([ch(a[0] - b[0]) for a, b in itertools.combinations(S, 2)], default=None)
    c_nd = min([ch(a[0] - b[0]) for a, b in itertools.combinations(S, 2) if a[1][0] != a[1][1] and b[1][0] != b[1][1]], default=None)
    av = [abs(v) for v in d["v"]]
    rec = dict(e=e, F=d["F"], F_left=d["F_left"], v_min=min(av) if av else None, v_max=max(av) if av else None,
               chord_min_with_doubles=float(c_all) if c_all is not None else None,
               chord_min_no_doubles=float(c_nd) if c_nd is not None else None, dps=d["dps"], s=time.time() - t0)
    out.append(rec)
    print(json.dumps(rec), flush=True)
    json.dump(dict(n=n, beta=beta, scan=out), open(HERE / "data" / f"scan_n{n}_{beta.replace('/', '_')}.json", "w"), indent=1)
