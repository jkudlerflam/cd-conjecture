"""Label-dependent overlap cost: like pairs pay V_like(r) = U + dV (r = 1..s-1; r = 0 is Pauli-forbidden), unlike
pairs pay U.  Strong-coupling squeezed model (heuristic, two-body scattering lengths at band bottom):
   per contact  H = (C t / 2) [ delta (P - 1)  +  2 (a_o^like - a_o^un) * 1[like] ]   ->  Gamma/J = 2 (a_o^like - a_o^un)/delta
Gamma > 0: like contacts cost more (unlike-favouring; n = 2 equal content -> XXZ Delta = 1 + Gamma/J, Ising-locked
for Gamma/J > 0 is only marginal at Gamma = 0+, gapped beyond); Gamma < 0: like-favouring -> demix at Gamma/J <~ -2.
Tolerance: |dV| such that |Gamma/J| = 1.  usage: python contact.py"""
import numpy as np
from mpmath import mpf
from twobody import scatlen, delta
import json
out = []
print(' s   U     delta        dGamma/J per unit dV/U     |dV|/U for |Gamma/J|=1')
for U in [1.0, 2.0, 4.0]:
    for s in range(2, 11):
        d = delta([U] * s)
        eps = 1e-6
        ao_un = scatlen([U] * s, 'odd')
        ao_l = scatlen([U] + [U * (1 + eps)] * (s - 1), 'odd')
        slope = float(2 * (ao_l - ao_un) / eps / d)   # Gamma/J per unit (dV/U)
        tol = 1 / abs(slope)
        out.append(dict(U=U, s=s, delta=d, GammaJ_per_dVrel=slope, tol_dVrel=tol))
        print(f'{s:2d} {U:4} {d:11.3e} {slope:14.4e} {tol:14.3e}')
json.dump(out, open('data/contact.json', 'w'), indent=0)
