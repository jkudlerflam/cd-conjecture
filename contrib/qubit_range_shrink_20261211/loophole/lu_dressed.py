#!/usr/bin/env python3
"""Product-state codes: classical words dressed by position-dependent one-qubit unitaries u_0..u_{l-1} (codewords
(x)_j u_j|w_j>), one-site-invariant Q.  For every 3-subset of 4-bit words (and K random dressings each), report the
number of non-achievable bond directions at range r.  Usage: lu_dressed.py d l r K [max_sets (random sample)]"""
import sys, itertools, json
import numpy as np
from feas import deficiency
from functools import reduce
d, l, r, K = map(int, sys.argv[1:5]); MAXS = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
rng = np.random.default_rng(0)
def haar2():
    q, rr = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))); return q * (np.diag(rr) / abs(np.diag(rr)))
best = 99; nsets = 0; hist = {}
allsets = list(itertools.combinations(range(2 ** l), d)); rng.shuffle(allsets)
for words in allsets[:MAXS]:
    V0 = np.zeros((2 ** l, d)); V0[list(words), range(d)] = 1
    for k in range(K):
        U = reduce(np.kron, [haar2() for _ in range(l)])
        f, kdef = deficiency(U @ V0, l, r)
        hist[kdef] = hist.get(kdef, 0) + 1
        best = min(best, kdef)
    nsets += 1
print(json.dumps({'d': d, 'l': l, 'r': r, 'K': K, 'sets': nsets, 'min_deficiency': best, 'hist': hist}))
