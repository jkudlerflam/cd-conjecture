"""Validation: (1) PBC DMRG (wmps) vs med.py ring ED (min over T^m momenta) at small L;
(2) OBC DMRG vs dense ED of the same site-term list (checks the MPO assembly)."""
import sys, os, time, json, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversary', 'round2'))
import numpy as np
import med
from wmps import run, site_terms, FORB, MM
res = []
cases = [(1, 32, (1, 1, 1, 1), dict(J=0.1, J2=0.1)), (1, 32, (0, 1, 1, 2), dict(J=0.1, J2=0.1)),
         (1, 24, (1, 1, 1, 0), dict(J=0.5, J2=0.5)),
         (3, 24, (1, 1, 2), dict(J=0.25, Js=0.25)), (3, 24, (0, 2, 2), dict(J=0.25, Js=0.25)),
         (3, 27, (1, 1, 2), dict(J=0.5, Js=0.5))]
for q, L, c, kw in cases:
    t = 128 / 3 if q == 3 else 1.0
    P = L // MM[q]
    e_ed = min(med.low(med.build(q, L, c, k, J=kw.get('J', 0), Js=kw.get('Js'), J2=kw.get('J2', 0),
                                 dV={8: 0.} if q == 3 else None), 1)[0] for k in range(P)) / t
    best = None
    for seed in range(2):
        o, _, _ = run(q, L, c, chis=(120,), bc='periodic', seed=seed, sweeps=20, **kw)
        best = o[-1]['E'] if best is None else min(best, o[-1]['E'])
    print('PBC', q, L, c, kw, 'med', round(e_ed, 10), 'dmrg', round(best, 10), 'diff', best - e_ed, flush=True)
    res.append(dict(kind='pbc', q=q, L=L, c=c, kw=kw, med=e_ed, dmrg=best, diff=best - e_ed))

def dense_obc(q, L, c, **kw):
    m = MM[q]; F = FORB[q]; N = sum(c)
    confs = []
    for xs in itertools.combinations(range(L), N):
        if any((b - a) in F for a, b in itertools.combinations(xs, 2)): continue
        if tuple(sum(1 for x in xs if x % m == r) for r in range(m)) != tuple(c): continue
        confs.append(frozenset(xs))
    idx = {s: i for i, s in enumerate(confs)}; n = len(confs)
    H = np.zeros((n, n))
    for coef, dct in site_terms(q, L, bc='open', U=0., **kw):
        for s in confs:
            occ = set(s); amp = coef
            for x, o in dct.items():
                if o in ('n',) and x not in occ: amp = 0; break
                if o == 'P0' and x in occ: amp = 0; break
                if o == 'c':
                    if x not in occ: amp = 0; break
                    occ.discard(x)
            if amp == 0: continue
            ok = True
            for x, o in dct.items():
                if o == 'cd':
                    if x in occ: ok = False; break
                    occ.add(x)
            if not ok: continue
            t2 = frozenset(occ)
            assert t2 in idx, 'move left valid space'
            H[idx[t2], idx[s]] += amp
    assert np.allclose(H, H.T)
    return np.linalg.eigvalsh(H)[0] + 2 * N

for q, L, c, kw in [(1, 32, (1, 1, 1, 1), dict(J=0.25, J2=0.25)), (3, 30, (1, 1, 2), dict(J=0.25, Js=0.25))]:
    e = dense_obc(q, L, c, **kw)
    o, _, _ = run(q, L, c, chis=(200,), sweeps=30, **kw)
    print('OBC', q, L, c, 'dense', e, 'dmrg', o[-1]['E'], 'diff', o[-1]['E'] - e, flush=True)
    res.append(dict(kind='obc', q=q, L=L, c=c, kw=kw, dense=e, dmrg=o[-1]['E'], diff=o[-1]['E'] - e))
json.dump(res, open('validate.json', 'w'), indent=1)
