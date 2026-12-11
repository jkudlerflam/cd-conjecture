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

# contacts model (mixing workstream) vs effmodel_contacts.py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mixing'))
import effmodel_contacts as EC
from twobody import TwoBody
for q, m, L, N in [(3, 3, 12, 3), (1, 4, 16, 3), (3, 3, 18, 2)]:
    t = 128 / 3 if q == 3 else 1.0
    pars = dict(tau=1.0 * t, W=10 * t, Vp=-2.2 * t, Vm=-1.7 * t, X=-2 * t)
    legs = EC.legdata(L, q, N)
    M = Model(m, L, tau=pars['tau'], W=pars['W'], Vp=pars['Vp'], Vm=pars['Vm'], X=pars['X'])
    tb = TwoBody(m, tau=pars['tau'], W=pars['W'], Vp=pars['Vp'], Vm=pars['Vm'], X=pars['X'])
    for c in LE.compositions(N, m):
        Bx, H = EC.build(L, q, c, pars, legs=legs)
        if not Bx: continue
        ref = np.sort(np.linalg.eigvalsh(H.toarray()))
        mine = np.sort(np.concatenate([np.linalg.eigvalsh(M.H(c, k).toarray()) for k in range(L // m) if M.H(c, k) is not None]))
        assert len(mine) == len(ref) and np.abs(mine - ref).max() < 1e-8 * t, (m, c)
        if N == 2:
            d = [a for a in range(m) if c[a]]; delta = 0 if len(d) == 1 else (d[1] - d[0])
            w = tb.spectrum(L, delta, k=3)
            assert np.abs(w - M.levels(c, 0, 3)).max() < 1e-8 * t
    print('contacts model m', m, 'L', L, 'N', N, ': lad.py (and twobody.py for N=2) agree with effmodel_contacts.py')
