"""Checks of lad.py against round-1 ladder_eff.py (literal leading model, m=3,4)."""
import sys, numpy as np, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'constructions_quantum'))
import ladder_eff as LE
from lad import Model
for q, m, L, N, tau in [(1, 4, 16, 3, 1.3), (3, 3, 15, 3, 0.7), (1, 4, 12, 3, 2.0)]:
    M = Model(m, L, tau=tau)
    ls = LE.leg(L, q, N)
    for c in LE.compositions(N, m):
        Bx, H = LE.ladder_H(L, q, c, tau, legstates=ls)
        if not Bx: continue
        ref = np.sort(np.linalg.eigvalsh(H.toarray()))
        mine = []
        for k in range(L // m):
            Hk = M.H(c, k)
            if Hk is not None: mine += list(np.linalg.eigvalsh(Hk.toarray()))
        mine = np.sort(mine)
        assert len(mine) == len(ref), (c, len(mine), len(ref))
        err = np.abs(mine - ref).max()
        assert err < 1e-9, (m, c, err)
    print('m', m, 'L', L, 'N', N, 'all contents agree with ladder_eff (all momenta)')
t0 = time.time()
M = Model(4, 32, tau=3.0)
print('L=32 N=4 tau=3: single', min(M.levels((4, 0, 0, 0), k) [0] for k in range(8)),
      'one-of-each', min(M.levels((1, 1, 1, 1), k)[0] for k in range(8)), time.time() - t0, 's')
