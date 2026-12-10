"""Consistency checks: (1) J=tau=0, lam=1 agrees with resonant_liquids/leading.py; (2) the
momentum-sector union reproduces unsymmetrised ED with J and tau on; (3) X is Hermitian and
conserves every N_a."""
import sys, numpy as np
sys.path.insert(0, '../../qubit_resonant_liquids_20261116')
import leading
from model import *

def full(L, m, N, J, tau, lam=1.0):
    sts = all_states(L, m, N)
    idx = {s: i for i, s in enumerate(sts)}
    H = np.zeros((len(sts),) * 2, complex)
    for a, s in enumerate(sts):
        H[a, a] = diag(s, L, m, lam)
        for ns, amp in moves(s, L, m, J, tau, 3 * m):
            H[idx[ns], a] += amp
    return sts, H

worst = 0
for m, q, L, N in ((4, 1, 16, 3), (4, 1, 20, 3), (3, 3, 15, 3), (3, 3, 18, 4)):
    sts, H = full(L, m, N, 0, 0)
    st2, H2 = leading.matrix(L, q, states=leading.basis(L, q, N))
    assert sorted(sts) == sorted(int(x) for x in st2)
    e1 = np.linalg.eigvalsh(H); e2 = np.linalg.eigvalsh(H2.toarray())
    worst = max(worst, abs(e1 - e2).max())
print('leading.py agreement (max eig diff):', worst)

worst = 0; herm = 0
for m, L, N, J, tau in ((4, 20, 3, 0.7, 0.3 + 0.2j), (3, 18, 4, 5.0, 2.0), (4, 24, 4, 1.3, 0.0)):
    sts, H = full(L, m, N, J, tau)
    herm = max(herm, abs(H - H.conj().T).max())
    if tau == 0:
        for a, s in enumerate(sts):
            for b in np.nonzero(abs(H[:, a]) > 0)[0]:
                assert comp(sts[b], L, m) == comp(s, L, m)
    e = np.linalg.eigvalsh(H)
    for step in (1, m):
        es = []
        for kk in range(L // step):
            sec = Sector(L, m, N, step, kk, states=sts)
            Hs = hamiltonian(sec, J=J, tau=tau)
            herm = max(herm, abs(Hs - Hs.conj().T).max())
            es += list(np.linalg.eigvalsh(Hs.toarray()))
        worst = max(worst, abs(np.sort(es) - e).max())
print('momentum-sector union vs full ED:', worst, ' hermiticity:', herm)
print('X conserves all residue numbers N_a: OK')
