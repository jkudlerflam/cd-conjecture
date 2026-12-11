"""Half-ring entanglement entropy of the K=0 ground state in one composition sector.
Calibration: single-residue sector with dV={m: 2t} (coarse chain = free fermions, c=1).
S(L/2) at L, 1.5L, 2L; c_est from slope dS/d ln L * 3 (CFT, periodic, half cut).
Usage: python ent.py q comp_template J dVm L1,L2,...   comp_template like 0,0,1,1 (scaled by L/L0)"""
import sys, json
import numpy as np
from collections import defaultdict
from scipy.sparse.linalg import eigsh
from model import *

def ground(q, L, c, J, dV):
    p = params(q); t = p['t']
    S = Sector(q, L, c, 0, J=J * t, dV=dV)
    H = S.matrix()
    if H.shape[0] <= 1500:
        w, v = np.linalg.eigh(H.toarray()); vec = v[:, 0]; e = w[0]
    else:
        w, v = eigsh(H, k=1, which='SA', tol=1e-12); vec = v[:, 0]; e = w[0]
    return S, vec, e / t

def entropy(S, vec, ell):
    L, m = S.L, S.m; full = (1 << L) - 1; lm = (1 << ell) - 1
    blocks = defaultdict(lambda: defaultdict(dict))
    for r, a in zip(S.basis, vec):
        per = S.reps_all[r]; amp = a / np.sqrt(per)
        s = r
        for k in range(per):
            left, right = s & lm, s >> ell
            key = tuple(sum(1 for j in range(ell) if left >> j & 1 and j % m == b) for b in range(m))
            blocks[key][left][right] = blocks[key][left].get(right, 0) + amp
            sh = m
            s = ((s << sh) | (s >> (L - sh))) & full
    ent = 0.0; tot = 0.0
    for key, rows in blocks.items():
        lefts = list(rows); rights = sorted({x for d in rows.values() for x in d})
        ri = {x: i for i, x in enumerate(rights)}
        M = np.zeros((len(lefts), len(rights)), dtype=vec.dtype)
        for i, l in enumerate(lefts):
            for x, a in rows[l].items(): M[i, ri[x]] = a
        sv = np.linalg.svd(M, compute_uv=False) ** 2
        sv = sv[sv > 1e-16]; tot += sv.sum(); ent -= (sv * np.log(sv)).sum()
    return ent, tot

if __name__ == '__main__':
    q = int(sys.argv[1]); tmpl = [int(x) for x in sys.argv[2].split(',')]
    J = float(sys.argv[3]); dvm = float(sys.argv[4]); Ls = [int(x) for x in sys.argv[5].split(',')]
    p = params(q); m = p['m']; L0 = Ls[0]; out = []
    for L in Ls:
        c = tuple(x * L // L0 for x in tmpl)
        dV = {m: dvm * p['t']} if dvm else None
        S, vec, e = ground(q, L, c, J, dV)
        s, tot = entropy(S, vec, L // 2)
        out.append(dict(L=L, comp=c, E0=e, S_half=s, norm=tot, dim=len(S.basis)))
        print(out[-1], flush=True)
    if len(out) > 1:
        x = np.log([o['L'] for o in out]); y = [o['S_half'] for o in out]
        slope = np.polyfit(x, y, 1)[0]
        print('c_est (3*slope) =', 3 * slope)
    json.dump(out, open(f'ent_q{q}_{"".join(map(str, tmpl))}_J{J}_dV{dvm}_L{"-".join(map(str, Ls))}.json', 'w'), indent=1)
