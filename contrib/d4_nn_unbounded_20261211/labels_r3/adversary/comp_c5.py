"""CO5: C4c/C5 on the literal candidate bond (used as data), own ED: open chain L, N objects, lowest energy per
total-Sz sector, e_N = E_N/N; ferro choice e = (0,0,-V)."""
import numpy as np, sys
sys.path.insert(0, '.'); sys.path.insert(0, '../../candidates')
import edtools as E
from r3_comp_spin1_channels import bond
L = 8; nocc = [0, 1, 1, 1]; mz = [0, 1, 0, -1]
for V in (2.0, 4.0):
    h = bond(t=1.0, e=(0.0, 0.0, -V)); assert np.allclose(h, h.T) and h.shape == (16, 16)
    digs = E._digits(np.arange(4**L), L, 4)
    occ = np.array(nocc)[digs].sum(1); M = np.array(mz)[digs].sum(1)
    row = []
    for N in range(1, 5):
        Es = {}
        for m in range(0, N+1):
            b = np.where((occ == N) & (M == m))[0]
            Es[m] = E.lowest(E.build(h, L, 4, b, pbc=False), 1)[0]
        row.append((N, round(Es[0]/N, 3), 'maxspin' if abs(Es[N]-Es[0]) < 1e-8 else 'not maxspin'))
    print('V=%g L=%d e_N:' % (V, L), row)
