"""Selected sectors at larger L (mixed regime). Usage:
python targeted.py q L ratio sign J1,J2 comp1,comp2,... K1,K2,...  (comp as digit string)"""
import json, sys, time
import numpy as np
from model import *
from scipy.sparse.linalg import eigsh

q, L = int(sys.argv[1]), int(sys.argv[2]); ratio = None if sys.argv[3] == 'None' else float(sys.argv[3])
sgn = int(sys.argv[4]); Js = [float(x) for x in sys.argv[5].split(',')]
comps = [tuple(int(ch) for ch in c) for c in sys.argv[6].split(',')]
ks = [int(k) for k in sys.argv[7].split(',')]
p = params(q); t = p['t']; m = p['m']; out = {}
fn = f'targeted_q{q}_L{L}_r{ratio}_s{sgn}_' + sys.argv[6].replace(',', '-') + '.json'
for c in comps:
    t0 = time.time(); reps = enum_reps(L, m, sum(c), c)
    for k in ks:
        if k < 0: k = L // m // 2
        H0, X = parts(q, L, c, k, ratio=ratio, reps=reps)
        for J in Js:
            H = H0 + sgn * J * t * X
            e = np.sort(eigsh(H, k=3, which='SA', tol=1e-9)[0]) if H.shape[0] > 1500 else np.linalg.eigvalsh(H.toarray())[:3]
            out[f'{"".join(map(str, c))}_{k}_J{J}'] = [float(x) / t for x in e]
            print(c, k, J, H.shape[0], [round(float(x) / t, 5) for x in e], round(time.time() - t0, 1), flush=True)
        json.dump(out, open(fn, 'w'), indent=1)
