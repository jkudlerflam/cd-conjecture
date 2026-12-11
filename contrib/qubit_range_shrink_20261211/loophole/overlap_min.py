#!/usr/bin/env python3
"""Minimise the alignment-overlap obstruction  c(C) = sum_{i,N} |[G_i(N),P_N(h_j)]|^2/(|G_i|^2|P_N(h_j)|^2)  over codes
C = span(V) in Gr(d, 2^l) (BFGS, finite differences, restarts).  c(C) > 0 for all C <=> (by Lemma O) no exact compiler
at any range for any block code with these (d, l).   Usage: overlap_min.py d l restarts"""
import sys, json
import numpy as np
from scipy.optimize import minimize
from overlap import G_matrix, parent
d, l, nres = map(int, sys.argv[1:4])
Ns = (3, 4)
rng = np.random.default_rng(0)
hs = []
for _ in range(2):
    h = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d)); hs.append(h + h.conj().T)
Ps = {N: [parent(h, d, N) for h in hs] for N in Ns}


def c_of(x):
    W = (x[:x.size // 2] + 1j * x[x.size // 2:]).reshape(2 ** l, d)
    V, _ = np.linalg.qr(W)
    tot = 0.0
    for N in Ns:
        for i in range(1, l):
            G = G_matrix(V, l, N, i)
            gn2 = np.linalg.norm(G) ** 2
            for P in Ps[N]:
                tot += np.linalg.norm(G @ P - P @ G) ** 2 / (gn2 * np.linalg.norm(P) ** 2 + 1e-300)
    return tot


res = []
for k in range(nres):
    x0 = rng.normal(size=2 * d * 2 ** l)
    r = minimize(c_of, x0, method='BFGS', options={'maxiter': 300})
    res.append(float(r.fun))
    print('restart', k, 'c_min=%.4e' % r.fun, 'nit', r.nit, flush=True)
print(json.dumps({'d': d, 'l': l, 'Ns': Ns, 'restarts': nres, 'c_min': min(res), 'all': res}))
