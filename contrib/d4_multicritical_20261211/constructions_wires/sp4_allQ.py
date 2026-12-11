"""Check whether the Q=(0,0) ground state is the true ring ground state on the Sp(4) line (L = 8, all charge sectors,
all momenta).  python sp4_allQ.py PHI_OVER_PI ...   ~20 s per phi."""
import sys
from common import *
import sp4_ed
for p in sys.argv[1:]:
    h = sp4_ed.bond(float(p) * np.pi); L = 8
    eall = min(low_levels(h, L, None, None, nev=1))
    e00 = min(low_levels(h, L, sp4_ed.Q2, [0, 0], nev=1))
    print(p, 'E0(all)=%.6f  E0(Q=0)=%.6f  diff=%.2e' % (eall[0], e00[0], e00[0] - eall[0]), flush=True)

def total_spin(psi, L):
    """<S_tot^2> of a full d^L vector (spin-3/2 sites)."""
    out = 0
    for S in (SX, SY, SZ):
        v = np.zeros_like(psi)
        for j in range(L):
            T = psi.reshape(4 ** j, 4, 4 ** (L - j - 1))
            v += np.einsum('ab,ibk->iak', S, T).ravel()
        out += np.vdot(v, v).real
    return out
