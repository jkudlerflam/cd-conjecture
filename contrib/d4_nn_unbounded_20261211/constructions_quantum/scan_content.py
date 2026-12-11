import sys, json, numpy as np
from ladder_eff import *
q = int(sys.argv[1]); L = int(sys.argv[2]); N = int(sys.argv[3])
taus = [float(x) for x in sys.argv[4].split(',')]
m = LD.parameters(q)['m']
ls = leg(L, q, N)
seen = set(); res = {}
for c in compositions(N, m):
    key = tuple(sorted(c, reverse=True))
    # residue relabeling by translation is a symmetry only cyclically; just do canonical cyclic rep
    cyc = min(tuple(c[i:] + c[:i]) for i in range(m))
    if cyc in seen: continue
    seen.add(cyc)
    for tau in taus:
        B, H = ladder_H(L, q, cyc, tau, legstates=ls)
        if len(B) == 0: continue
        e = lowest(H, 1)[0]
        res.setdefault(str(cyc), {})[tau] = (float(e), len(B))
for k, v in sorted(res.items(), key=lambda kv: list(kv[1].values())[0][0]):
    print(k, {t: round(e, 5) for t, (e, n) in v.items()}, 'dim', list(v.values())[0][1])
