"""Above threshold: ground composition and low spectrum vs J at fixed density.
Usage: python mixed.py q nu_inv L ratio sign J1,J2,...  [maxmin]
Stores, per J, the lowest 3 levels of every (composition, K) sector (E relative to the
exact single-residue ground energy 0)."""
import json, sys, time
import numpy as np
from model import *
from scipy.sparse.linalg import eigsh

def low(H, k=3):
    n = H.shape[0]
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=min(k, n - 2), which='SA', tol=1e-9)[0])

if __name__ == '__main__':
    q, nu_inv, L = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ratio = None if sys.argv[4] == 'None' else float(sys.argv[4]); sgn = int(sys.argv[5])
    Js = [float(x) for x in sys.argv[6].split(',')]
    maxmin = int(sys.argv[7]) if len(sys.argv) > 7 else None
    p = params(q); m, t = p['m'], p['t']; N = L // nu_inv; P = L // m
    comps = compositions(N, m)
    if maxmin is not None: comps = [c for c in comps if N - max(c) <= maxmin]
    res = {}
    t0 = time.time()
    blocks = {}
    for c in comps:
        reps = enum_reps(L, m, N, c)
        for k in range(P // 2 + 1):
            H0, X = parts(q, L, c, k, ratio=ratio, reps=reps)
            if H0.shape[0]: blocks[(c, k)] = (H0, sgn * t * X)
    for J in Js:
        ev = {f'{"".join(map(str, c))}_{k}': [float(x) for x in low(H0 + J * X)]
              for (c, k), (H0, X) in blocks.items()}
        res[J] = ev
        gs = min(ev, key=lambda s: ev[s][0]); e = ev[gs][0]
        other = min(v[0] for s, v in ev.items() if s.split('_')[0] != gs.split('_')[0])
        print(J, gs, round(e / t, 5), 'comp gap', round((other - e) / t, 5), flush=True)
    fn = f'mixed_q{q}_nu{nu_inv}_L{L}_r{ratio}_s{sgn}' + (f'_mm{maxmin}' if maxmin else '') + '.json'
    json.dump(dict(q=q, L=L, N=N, P=P, t=t, ratio=ratio, sign=sgn, spectra=res,
                   sec=round(time.time() - t0, 1)), open(fn, 'w'))
