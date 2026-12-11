"""Ground energy per residue composition (min over T^m momenta) for a list of coupling points.
usage: python scan.py q L N pointsfile out.json [kset: all|0]  [comps: all|c1,c2,...]
pointsfile: JSON list of dicts {J, Js, J2, dV:{g:v}} (units of t)."""
import json, sys, time
import numpy as np
from amodel import *
q, L, N = map(int, sys.argv[1:4]); pts = json.load(open(sys.argv[4])); out = sys.argv[5]
kset = sys.argv[6] if len(sys.argv) > 6 else 'all'
p = params(q); m, t = p['m'], p['t']; P = L // m
comps = compositions(N, m) if len(sys.argv) <= 7 or sys.argv[7] == 'all' else \
    [tuple(int(ch) for ch in s) for s in sys.argv[7].split(',')]
ks = range(P // 2 + 1) if kset == 'all' else [int(x) for x in kset.split(',')]
t0 = time.time(); blocks = {}
for c in comps:
    reps = enum_reps(L, m, N, c)
    for k in ks:
        pr = build(q, L, c, k, reps)
        if pr['n']: blocks[(c, k)] = pr
print('built', len(blocks), round(time.time() - t0, 1), flush=True)
res = []
for pt in pts:
    dV = {int(g): v for g, v in pt.get('dV', {}).items()}
    E = {}
    for (c, k), pr in blocks.items():
        H = assemble(pr, J=pt.get('J', 0), Js=pt.get('Js'), J2=pt.get('J2', 0), dV=dV, t=t)
        e = lowest(H, 2) / t
        key = ''.join(map(str, c))
        E.setdefault(key, []).append((float(e[0]), k, float(e[1]) if len(e) > 1 else None))
    best = {c: min(v) for c, v in E.items()}
    order = sorted(best, key=lambda c: best[c][0])
    res.append(dict(pt=pt, best={c: best[c] for c in order}))
    print(pt, ' | '.join(f'{c}:{best[c][0]:.4f}(k{best[c][1]})' for c in order[:6]), flush=True)
json.dump(dict(q=q, L=L, N=N, sec=round(time.time() - t0, 1), res=res), open(out, 'w'), indent=0)
