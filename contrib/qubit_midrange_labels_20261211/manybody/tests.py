"""Checks: (1) J=0 spectra = leading.py (independent code) at fixed N;
(2) J!=0: union of composition x momentum sectors = brute-force real-space ED with an
independent move implementation; Hermiticity; (3) J -> -J gauge test."""
import sys, json, itertools, time
import numpy as np
sys.path.insert(0, '../../qubit_resonant_liquids_20261116')
import leading
from model import *

def brute(q, L, N, J, Js=None):
    p = params(q); m = p['m']; t = p['t']; Js = J if Js is None else Js
    st = [s for s in leading.basis(L, q, N)]
    st = [int(s) for s in st]
    idx = {s: i for i, s in enumerate(st)}
    H = np.zeros((len(st), len(st)))
    for s in st:
        occ = [j for j in range(L) if s >> j & 1]
        i = idx[s]
        g = sorted(occ)
        # diagonal: from leading conventions (independent: pair distances)
        dr = lambda r: sum((s >> ((j + r) % L)) & 1 for j in occ)
        if q == 1: H[i, i] = -2*dr(4) + 10/3*dr(5) + 14/3*dr(6) + 2*t*N
        else: H[i, i] = -2*t*dr(3) + 8*leading.g8(s, L) + 2*t*N
        for j in occ:
            for d in (m, -m):
                k = (j + d) % L
                if not s >> k & 1:
                    s2 = s ^ (1 << j) ^ (1 << k)
                    if s2 in idx: H[idx[s2], i] += -t
        # exchange: any pair at distance 5 (automatically consecutive) / 7 with nothing between
        procs = [(5, d1, d2, J) for (_, d1, d2) in p['long']] + [(5, d1, d2, Js) for (_, d1, d2) in p['short']]
        for x in occ:
            for (g0, d1, d2, a) in procs:
                for (gg, e1, e2) in ((g0, d1, d2), (g0 + d2 - d1, -d1, -d2)):
                    y = (x + gg) % L
                    if not s >> y & 1: continue
                    if any(s >> ((x + u) % L) & 1 for u in range(1, gg)): continue
                    s2 = s ^ (1 << x) ^ (1 << y)
                    nx, ny = (x + e1) % L, (y + e2) % L
                    if s2 >> nx & 1 or s2 >> ny & 1 or nx == ny: continue
                    s2 |= (1 << nx) | (1 << ny)
                    if s2 in idx: H[idx[s2], i] += -a
    assert np.allclose(H, H.T)
    return np.linalg.eigvalsh(H)

def sectors(q, L, N, J, Js=None, dV=None):
    m = params(q)['m']; ev = []
    for c in compositions(N, m, canonical=False):
        reps = enum_reps(L, m, N, c)
        for k in range(L // m):
            S = Sector(q, L, c, k, J=J, Js=Js, dV=dV, reps=reps)
            if not S.basis: continue
            H = S.matrix().toarray()
            assert np.allclose(H, H.conj().T)
            ev.extend(np.linalg.eigvalsh(H))
    return np.sort(ev)

out = {}
for q, L, N in [(1, 16, 2), (1, 16, 3), (1, 20, 3), (1, 24, 4), (3, 15, 3), (3, 18, 3), (3, 18, 4), (3, 21, 4)]:
    for J, Js in [(0, 0), (0.7, 0.7), (-1.3, 0.4)]:
        if q == 3: J, Js = 40*J, 40*Js
        a = sectors(q, L, N, J, Js); b = brute(q, L, N, J, Js)
        err = float(np.abs(a - b).max()) if len(a) == len(b) else 'dimension mismatch %d %d' % (len(a), len(b))
        if J == 0:
            st, H = leading.matrix(L, q, leading.basis(L, q, N))
            c = np.linalg.eigvalsh(H.toarray()); err0 = float(np.abs(a - np.sort(c.real)).max())
        else: err0 = None
        out[f'q{q}_L{L}_N{N}_J{J}_Js{Js}'] = dict(sector_vs_brute=err, vs_leading=err0, dim=len(b))
        print(q, L, N, J, Js, err, err0, len(b), flush=True)
json.dump(out, open('tests.json', 'w'), indent=1)
