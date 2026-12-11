#!/usr/bin/env python3
"""Toy D diagnostics: isolate (a) time-0 sector label, (b) defect statistics, (c) cut crossing
of a charge-carrying defect.  Rule = fermionic aux (p(D)=1, exact) with one ingredient changed."""
import json, numpy as np
from scipy.linalg import eigh
from ringlib import Z_exact
from ring_gradings import toyD

def Zvar(R, beta, cutD, proj):
    pv, P = R.parity([0, 1, 1]); _, Pc = R.parity([0, 1, 0])
    Z = 0.0
    for s in (1, -1):
        H = np.zeros((R.N, R.N))
        for r, c, amp, sites, cut in R.elems:
            K = [k for k in sites if pv[r, k] != pv[c, k]]
            f = 1.0
            if len(K) == 2 and cut:
                codemove = any((R.states[r, k] == 1) != (R.states[c, k] == 1) for k in sites)
                if codemove or cutD == 'fermion':
                    f = s * (P[c] if cutD != 'codeP' else Pc[c])
            H[r, c] += amp * f
        w, U = eigh(H)
        pr = 0.5 * (1 + s * (P if proj == 'tot' else Pc))
        Z += float(np.sum(np.exp(-beta * w) * np.einsum('ik,i,ik->k', U, pr, U)))
    return Z

out = []
for L in (4, 5, 6):
    for mob in (True, False):
        R = toyD(L, h0=0.35 if mob else 0, h1=-0.45 if mob else 0)
        for beta in (3.0,):
            Zs = Z_exact(R.H_spin(), beta)
            row = dict(L=L, mobile=mob, beta=beta)
            for name, cutD, proj in [('exact rule', 'fermion', 'tot'),
                                     ('P_code projector', 'fermion', 'code'),
                                     ('cut twist sign from P_code', 'codeP', 'tot')]:
                row[name] = (Zvar(R, beta, cutD, proj) - Zs) / Zs
            out.append(row); print(row, flush=True)
json.dump(out, open('ring_cutdiag.json', 'w'), indent=1)
