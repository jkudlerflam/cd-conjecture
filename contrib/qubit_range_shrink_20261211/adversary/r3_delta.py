"""Adversary round 3: bandwidth Delta of the literal chiral bonds on the actual parameter schedules, vs U.
Also: is Delta minimised by the half/half on-site split? (Delta depends on how on-site terms are split into the bond;
Theorem G's Lam > 4 Delta refers to the bond actually used.)"""
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'families'))
import bonds
for t in (0.5, 0.3, 0.1):
    for n, D in ((2, 4.0 ** 6), (18, 4.0 ** 22), (2, 4096.0)):
        g, lam, U = t, t ** 5, t ** -30
        h = bonds.d8_chiral(w=0.5, D=D, g=g, lam=lam, U=U, u=1.0, chi=1.0, a=4.0, V=1.0)
        ev = np.linalg.eigvalsh(h); dg = np.real(np.diag(h))
        print('d8 t=%.2f n=%d D=%.3g  Delta/U=%.6f  maxdiag/U=%.6f mindiag=%.3g  lmin=%.3g' % (t, n, D, (ev[-1]-ev[0])/U, dg.max()/U, dg.min(), ev[0]))
    for n in (2, 8):
        D = 8.0 * (n + 1); U = t ** -12
        h = bonds.d7_chiral(w=0.5, D=D, g=t, lam=t ** 5, U=U, hb=t ** -3, nu=0.0, e=1.0, chi=1.0)
        ev = np.linalg.eigvalsh(h); dg = np.real(np.diag(h))
        print('d7 t=%.2f n=%d D=%g  Delta/U=%.6f  (Delta-U)=%.4g  a+D=%g  maxdiag-U=%.4g' % (t, n, D, (ev[-1]-ev[0])/U, ev[-1]-ev[0]-U, 4+D, dg.max()-U))
