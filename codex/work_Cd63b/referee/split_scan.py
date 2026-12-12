"""Referee: the sector estimate (2) and the intermediate inequalities (11), (13),
(14), (15) along the level split, by an independent Bethe solver.
Usage: python3 split_scan.py [fine]
"""
import time
import numpy as np
from bethe_ref import Model, split_checks, F_bethe, ell_b

import sys
if len(sys.argv) > 1 and sys.argv[1] == 'fine':
    cs = list(np.linspace(0, 1 / np.sqrt(2), 41)) + [1 / 3 - 1e-9, 1 / 3 + 1e-9]
    Ls = [2, 3, 4, 5, 6, 7, 8, 9, 10, 256, 512]
else:
    cs = [0.0, 0.05, 0.2, 0.3333, 0.3334, 0.5, 0.6, 0.68, 1 / np.sqrt(2)]
    Ls = [2, 3, 4, 5, 6, 8, 12, 16, 32, 64, 128]
gx, gw = np.polynomial.legendre.leggauss(20)
hs = (gx + 1) / 2
xgrid = np.linspace(-12, 12, 4001)
worst = dict(defect=0, var=0, r13=0, ikb=0, rho=0, s14=0, quad=0)
arg = {}
t0 = time.time()
for c in cs:
    mod = Model(c)
    l, b = ell_b(c)
    for L in Ls:
        ns = range(1, L // 2 + 1) if L <= 16 else sorted(set([1, 2, L // 8, L // 4, L // 2 - 1, L // 2]))
        for n in ns:
            if n < 1:
                continue
            out, dE = split_checks(mod, L, n, hs, xgrid if L <= 32 else xgrid[::4])
            Fd = F_bethe(mod, 2 * L, 2 * n) - 2 * F_bethe(mod, L, n)
            quad = np.sum(gw / 2 * dE)
            worst['quad'] = max(worst['quad'], abs(quad - Fd))
            ratio = L * abs(Fd) / (np.pi * mod.s * b)
            for key, val in (('defect', ratio), ('var', out['var']), ('r13', out['r13']),
                             ('ikb', out['ikb']), ('rho', out['rho']), ('s14', out['s14'])):
                if val > worst[key]:
                    worst[key] = val
                    arg[key] = (round(c, 4), L, n)
print(f"elapsed {time.time()-t0:.0f}s")
print(f"(8) integrated along split vs endpoint Bethe difference: max |diff| = {worst['quad']:.2e}")
print(f"(2) max L|F_2L(2n)-2F_L(n)|/(pi J s b) = {worst['defect']:.4f} at {arg['defect']}")
print(f"(11) max Var(v) / (4 pi s l/(l-1)) = {worst['var']:.4f} at {arg['var']}")
print(f"(13) max R(z) * l (1+c e^-2z) = {worst['r13']:.4f} at {arg['r13']}")
print(f"(4)  max l*(R(z)+R(-z)) [upper bound for l(I-kbar)] = {worst['ikb']:.4f} at {arg['ikb']}")
print(f"(15) max |rho_j - formula| = {worst['rho']:.2e}")
print(f"(14) max e^(2(Y_k-Y_j)) rho_k/rho_j (must be <=1) = {worst['s14']:.6f}")
