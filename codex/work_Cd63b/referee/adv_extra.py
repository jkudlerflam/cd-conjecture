"""Referee: denser adversarial scan at small L over (Delta, alpha0) on a fine grid,
to locate sup_B Q and confirm the maximizer sits at XX (Delta=0)."""
import numpy as np
from ed_core import sector_energies, sup_over_B
for L in (2, 3, 4, 5):
    best = (-1, None)
    for c in np.linspace(0, 1 / np.sqrt(2), 15):
        for a0 in np.linspace(0, 2 * np.pi, 49, endpoint=False):
            Jp, D, Jz = -np.cos(a0), -np.sin(a0), -c
            q = sup_over_B(sector_energies(L, Jp, D, Jz), sector_energies(2 * L, Jp, D, Jz), L, Jp, D, Jz)
            if q > best[0]:
                best = (q, (c, a0 / np.pi))
    # value at Delta=-1/sqrt2 maximized over alpha0
    qe = max(sup_over_B(sector_energies(L, -np.cos(a), -np.sin(a), -1/np.sqrt(2)),
                        sector_energies(2*L, -np.cos(a), -np.sin(a), -1/np.sqrt(2)), L,
                        -np.cos(a), -np.sin(a), -1/np.sqrt(2)) for a in np.linspace(0, 2*np.pi, 49, endpoint=False))
    print(f"L={L}: grid sup Q = {best[0]:.6f} at (c, alpha0/pi) = ({best[1][0]:.4f}, {best[1][1]:.4f}); "
          f"best at Delta=-1/sqrt2: {qe:.6f}", flush=True)
