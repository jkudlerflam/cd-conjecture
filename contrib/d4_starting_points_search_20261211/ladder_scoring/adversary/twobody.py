"""Two-body problem: is there a bound 1-2 pair (label gap at zero density)?  E(011) vs 2 E(010) and E(020)."""
import sys, numpy as np
from ladk import Sector
for V in (-2.2, -2.3, -1.8):
    for L in (24, 48, 60):
        e1 = Sector(L, (0, 1, 0), V=V).levels(1)[0]
        e11 = Sector(L, (0, 1, 1), V=V).levels(2)
        e20 = Sector(L, (0, 2, 0), V=V).levels(1)[0]
        print('V=%.1f L=%d  E1=%.6f  E(011)=%s  2E1=%.6f  E(011)-2E1=%.6f  L^2*(E011-2E1)=%.3f  E(020)-E(011)=%.6f L*=%.3f' % (
            V, L, e1, np.round(e11, 6), 2 * e1, e11[0] - 2 * e1, L * L * (e11[0] - 2 * e1), e20 - e11[0], L * (e20 - e11[0])), flush=True)
