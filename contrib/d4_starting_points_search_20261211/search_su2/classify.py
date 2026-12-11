"""Classify spin-3/2 scan points by GS-momentum pattern and print best-c estimates per class."""
import json, sys
import numpy as np
f = sys.argv[1]
rows = [json.loads(l) for l in open(f)]
def cls(r):
    sz = r['sizes']; Ls = sorted(sz, key=int)
    k = tuple(sz[L]['k0'] for L in Ls)
    if len(Ls) == 2: return 'FM/product'
    if k == (0, 3, 0): return 'P2 (period-2, k=pi at L=6)'
    if k[0] == 2 and k[2] == 0: return 'P4 (SU4-like, k=pi at L=4)'
    if k == (0, 0, 0): return 'K0 (all k=0)'
    return 'other/incomm'
out = {}
for r in rows:
    c = cls(r); r['cls'] = c
    p = r['params']; mu = np.array([p['l1'], p['l2'], p['l3']])
    est = r['c_4_8'] if c.startswith('P4') else r.get('c_6_8', np.nan)
    out.setdefault(c, []).append((est, r.get('ent', {}).get('c', np.nan), mu, r['sizes']['8']['Lgap'] if '8' in r['sizes'] else np.nan))
for c, lst in out.items():
    lst.sort(key=lambda x: -x[1] if np.isfinite(x[1]) else 0)
    print(f'== {c}: {len(lst)} points')
    for est, ent, mu, lg in lst[:int(sys.argv[2]) if len(sys.argv) > 2 else 8]:
        print(f'   mu=({mu[0]:+.3f},{mu[1]:+.3f},{mu[2]:+.3f})  c_cas={est:6.2f}  c_ent8={ent:5.2f}  8*gap={lg:.3f}')
