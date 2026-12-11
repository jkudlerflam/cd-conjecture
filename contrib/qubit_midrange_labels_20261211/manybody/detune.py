"""Like-label preference under epsilon^6 potential detunings, fixed density.
Delta_like(J) = min_mixed E0 - min_single E0 (both computed; single-residue E0 is no longer
0 once the like-pair potential V(m) is shifted).  J_c = root of Delta_like(J) (bisection).
Usage: python detune.py q nu_inv L family s1,s2,...   family in
  Dm    : dV = {m: +s*t}                      (pure D_m shift, i.e. the alpha diagonal |g|^2/t D_m)
  flat  : unlike consecutive-gap potentials moved toward the like value (s=1: H = Laplacian
          + V(m) on every word -> all words degenerate at J=0)
  flat57: same but only the exchange-active gaps (q=1: 5,7; q=3: 5,7 and G8=gap 8)
"""
import json, sys, time
import numpy as np
from model import *
from scipy.sparse.linalg import eigsh

def e0(H):
    n = H.shape[0]
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[0]
    return eigsh(H, k=1, which='SA', tol=1e-9)[0][0]

def dv(q, fam, s):
    t = params(q)['t']
    if fam == 'Dm': return {params(q)['m']: s * t}
    # Laplacian-form potentials (DERIVATION eq. 1) to be removed:
    if q == 1: full = {5: 16/3, 6: 20/3, 7: 2.0}; act = {5: 16/3, 7: 2.0}
    else: full = {5: 2*t, 7: 2*t, 8: 8.0}; act = full
    d = full if fam == 'flat' else act
    return {g: -s * v for g, v in d.items()}

def run(q, nu_inv, L, fam, s, ratio=None, sgn=1, maxmin=None):
    p = params(q); m, t = p['m'], p['t']; N = L // nu_inv; P = L // m
    single, mixed = [], []
    for c in compositions(N, m):
        if maxmin is not None and N - max(c) > maxmin: continue
        reps = enum_reps(L, m, N, c)
        for k in range(P // 2 + 1):
            H0, X = parts(q, L, c, k, ratio=ratio, dV=dv(q, fam, s), reps=reps)
            if not H0.shape[0]: continue
            (single if max(c) == N else mixed).append((H0, sgn * t * X, c, k))
    es = min(e0(b[0]) for b in single)
    f = lambda J: min(e0(H0 + J * X) for H0, X, c, k in mixed) - es
    d0 = f(0.0)
    if d0 <= 0: return dict(s=s, Es=es / t, Dlike0=d0 / t, Jc=0.0)
    lo, hi = 0.0, 0.25
    while f(hi) > 0:
        lo, hi = hi, 2 * hi
        if hi > 16: return dict(s=s, Es=es / t, Dlike0=d0 / t, Jc=None)
    for _ in range(25):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return dict(s=s, Es=es / t, Dlike0=d0 / t, Jc=(lo + hi) / 2)

if __name__ == '__main__':
    q, nu_inv, L, fam = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    ss = [float(x) for x in sys.argv[5].split(',')]
    maxmin = int(sys.argv[6]) if len(sys.argv) > 6 else None
    out = []
    fn = f'detune_q{q}_nu{nu_inv}_L{L}_{fam}.json'
    for s in ss:
        t0 = time.time(); r = run(q, nu_inv, L, fam, s, maxmin=maxmin); r['sec'] = round(time.time() - t0, 1)
        print(r, flush=True); out.append(r); json.dump(out, open(fn, 'w'), indent=1)
