"""Grand-canonical threshold: at mu6=-2t every single-residue state has E=0 (all N).
The ferromagnet is unstable iff some mixed cluster has E<0.  For N=2,3,4 on long rings,
J_c^(N)(L) = smallest J>0 with min over mixed compositions (K=0 and K=1) of E0 < 0.
Also J<0 (sign) and q=3 ratios Js/J."""
import json, sys, time
import numpy as np
from model import *
from scipy.sparse.linalg import eigsh

def e0(H):
    n = H.shape[0]
    if n <= 2500: return np.linalg.eigvalsh(H.toarray())[0]
    return eigsh(H, k=1, which='SA', tol=1e-9)[0][0]

def thresh(blocks, sgn, t, jmax=8.0):
    f = lambda J: min(e0(H0 + sgn * J * t * X) for H0, X in blocks)
    lo, hi = 0.0, 0.25
    while f(hi) > 0:
        lo, hi = hi, hi * 2
        if hi > jmax: return None
    for _ in range(30):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2

if __name__ == '__main__':
    q = int(sys.argv[1]); out = {}
    p = params(q); m, t = p['m'], p['t']
    ratios = [None] if q == 1 else [1.0, 0.0, -1.0]
    cases = {1: [(2, 128), (3, 48), (3, 96), (4, 48), (4, 72)],
             3: [(2, 126), (3, 48), (3, 96), (4, 48), (4, 72)]}[q]
    for N, L in cases:
        comps = [c for c in compositions(N, m) if sum(1 for a in c if a) > 1]
        for ratio in ratios:
            for sgn in (1, -1):
                t0 = time.time()
                blocks = []
                for c in comps:
                    reps = enum_reps(L, m, N, c)
                    for k in (0, 1):
                        blocks.append(parts(q, L, c, k, ratio=ratio, reps=reps))
                v = thresh(blocks, sgn, t)
                key = f'N{N}_L{L}_ratio{ratio}_sign{sgn}'
                out[key] = v; print(q, key, v, round(time.time() - t0, 1), flush=True)
                json.dump(out, open(f'gc_q{q}.json', 'w'), indent=1)
