#!/usr/bin/env python3
"""Classical word sets with PHASE-DEPENDENT terms Q_p (relaxation covering all codes  (x)_j u_j (classical), i.e.
product-state codes in a per-position orthonormal basis, dressed by any l-periodic product of one-qubit unitaries).
WLOG (per-position bit flips are such unitaries) word 0 = 0...0.  Usage: scan_cls.py d l r [indep=1]
Prints, for every word set, the number of non-achievable bond directions (0 = feasible for all bonds)."""
import sys, itertools, json
import numpy as np
from feas import deficiency
d, l, r = map(int, sys.argv[1:4]); indep = (sys.argv[4] != '0') if len(sys.argv) > 4 else True
best = None; nfeas = 0; cnt = 0
for rest in itertools.combinations(range(1, 2 ** l), d - 1):
    words = (0,) + rest
    V = np.zeros((2 ** l, d)); V[list(words), range(d)] = 1
    f, k = deficiency(V, l, r, indep=indep)
    cnt += 1
    if k == 0:
        nfeas += 1
        print('FEASIBLE', [format(w, f'0{l}b') for w in words], f, flush=True)
    if best is None or k < best[0]:
        best = (k, [format(w, f'0{l}b') for w in words], f)
print(json.dumps({'d': d, 'l': l, 'r': r, 'indep': indep, 'sets': cnt, 'feasible': nfeas, 'min_deficiency': best[0], 'best': best[1], 'f_best': best[2]}))
