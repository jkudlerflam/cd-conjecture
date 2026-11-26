"""Dressed one-particle band of the qubit chain at the physical chemical potential (C177 twob_phys.levels, ring L = 12,
number-filtered one-excitation states), for the new V/Delta = 8 bond: |t2|/t2_LO and u = |w|/|t2| (tuning condition u = 1)."""
import sys, numpy as np
import band as B, twob_phys as TP
r = 8.0
for D, hz in ((1 / 32, -3.8801), (0.029018210133013443, -3.8791274958685356)):
    cp = dict(Jx=0.5, Jy=-0.5, D=D, Jz=2.0, hz=hz)
    h = B.bond(**cp)
    Ev, e1, _, n1, _ = TP.levels(h, 12)
    f, fres = B.fit(e1, 12); t2 = -f['b2'] / 2; u = abs(f['a1'] / 2) / t2
    print('D=%.6f hz=%.6f: |t2|/t2_LO=%.4f u=|w|/|t2|=%.4f  one-excitation <N> %.2f-%.2f  min E1/|t2|=%+.3f  fit resid %.1e' % (D, hz, t2 / (1 / (2 * r)), u, np.nanmin(n1), np.nanmax(n1), np.nanmin(e1) / t2, fres))
