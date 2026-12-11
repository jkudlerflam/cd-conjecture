"""Canonical threshold at fixed density: J_c(L) = smallest J>0 at which some mixed-residue
sector (composition x T^m momentum) has E0 < 0 = single-residue ground energy (exact).
Usage: python jc.py q nu_inv Lmax ratio sign [maxminority]
Prints the winning sector at J_c and the ground composition at a few J above J_c."""
import json, sys, time
import numpy as np
from model import *
from scipy.sparse.linalg import eigsh

def e0(H):
    n = H.shape[0]
    if n <= 1500: return np.linalg.eigvalsh(H.toarray())[0]
    return eigsh(H, k=1, which='SA', tol=1e-8)[0][0]

def run(q, nu_inv, L, ratio, sgn, maxmin=None, Jgrid=None):
    p = params(q); m, t = p['m'], p['t']; N = int(L // nu_inv)
    comps = [c for c in compositions(N, m) if sum(1 for a in c if a) > 1]
    if maxmin is not None: comps = [c for c in comps if N - max(c) <= maxmin]
    blocks = {}
    for c in comps:
        reps = enum_reps(L, m, N, c)
        for k in range(L // m // 2 + 1):   # K and -K degenerate (reflection)
            H0, X = parts(q, L, c, k, ratio=ratio, reps=reps)
            if H0.shape[0]: blocks[(c, k)] = (H0, sgn * t * X)
    Jgrid = Jgrid or list(np.arange(0.1, 6.01, 0.1))
    prev = None; tab = []
    for J in Jgrid:
        ev = {key: e0(H0 + J * X) for key, (H0, X) in blocks.items()}
        best = min(ev, key=ev.get); tab.append((J, best, ev[best]))
        if ev[best] < 0:
            # bisection on the sectors within reach
            cand = sorted(ev, key=ev.get)[:6]
            lo, hi = (prev if prev is not None else 0.0), J
            for _ in range(30):
                mid = (lo + hi) / 2
                if min(e0(blocks[k][0] + mid * blocks[k][1]) for k in cand) > 0: lo = mid
                else: hi = mid
            jc = (lo + hi) / 2
            win = min(cand, key=lambda k: e0(blocks[k][0] + (jc + 1e-6) * blocks[k][1]))
            return dict(N=N, L=L, Jc=float(jc), winner=[[int(a) for a in win[0]], int(win[1])], nsect=len(blocks),
                        comps=len(comps))
        prev = J
    return dict(N=N, L=L, Jc=None, nsect=len(blocks))

if __name__ == '__main__':
    q, nu_inv, Lmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    ratio = None if sys.argv[4] == 'None' else float(sys.argv[4]); sgn = int(sys.argv[5])
    maxmin = int(sys.argv[6]) if len(sys.argv) > 6 else None
    m = params(q)["m"]; step = int(np.lcm(m, nu_inv))
    out = []
    fn = f'jc_q{q}_nu{nu_inv}_r{ratio}_s{sgn}' + (f'_mm{maxmin}' if maxmin else '') + '.json'
    L = step * max(1, int(np.ceil(2 * nu_inv / step)))
    while L <= Lmax:
        t0 = time.time(); r = run(q, nu_inv, L, ratio, sgn, maxmin); r['sec'] = round(time.time() - t0, 1)
        print(r, flush=True); out.append(r); json.dump(out, open(fn, 'w'), indent=1)
        L += step
