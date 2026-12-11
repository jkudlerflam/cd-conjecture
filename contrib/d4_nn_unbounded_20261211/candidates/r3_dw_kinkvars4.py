"""r3_dw_kinkvars4: d = 4 kink-variable chain (labels_r3/domain_types).  Claude Opus 5.5, 2026-12-11.

The site variable is the kink type s = phi_{j+1} - phi_j mod 4 between four degenerate phases phi in Z_4
(s = 0: no kink; s = 1, 2, 3: three kink types).  This is the exact NN form of a 3-site domain-wall model
(effmodel_kinks.py, map checked to 1e-14), so the labels here are domain-wall types, at the d = 4 maximum n = 4.

bond(n=4, kind='shift', sign=+1, t=1.0, lam=1.0, mu=0.0) -> 16x16, basis |s>|s'>, index 4s+s'.
  kind='shift': abelian (Z_4) kinks.  Hop (0,y)<->(y,0) amplitude sign*t, passing (x,y)<->(y,x) amplitude sign*lam.
                At t = lam this is the SU(4) swap chain minus its diagonal (XY-anisotropic SU(4) exchange).
  kind='potts': S_4 (Potts) kinks: every move that keeps x+y mod 4 and the kink number (recolouring of length-1
                domains, not a permutation of kink types).
  mu: chemical potential of kinks, -mu/2 (n_k (x) 1 + 1 (x) n_k).
Exact charges: kink number (on-site U(1), charges [0,1,1,1]); for 'shift' each kink type separately (U(1)^3).
Family parameter n is fixed at 4 (the number of phases cannot exceed d for an on-site Z_n): NO FAMILY.
Ratio of nonzero coefficients: t : lam : mu.

Expected: 'shift': three kink flavours + vacancy, passing = hopping (label exchange at the hop order); like pairs
have no move, so unlike neighbours are favoured (2').  It is the XY-anisotropic SU(4) chain (swap minus its
diagonal), i.e. the Delta = 0 point of the starting-points thread's item 5 (c ~ 3); the sign of t is gauge-irrelevant
(inversion parity).  [numerical] ring L = 8, density 3/4, equal content: c_chord 3.80 vs SU(4) calibration 3.74.
This is the ceiling of the domain-type mechanism at d = 4 (c = 3), not a family and not new physics.
'potts': kink types not conserved; numerics in labels_r3/domain_types/README.md (B3).
"""
import os, sys
import numpy as np


def bond(n=4, kind='shift', sign=+1.0, t=1.0, lam=1.0, mu=0.0):
    assert n == 4, 'd = 4: n = 4 phases only'
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'labels_r3', 'domain_types'))
    from effmodel_kinks import kink_bond
    h = kink_bond(4, kind, t=t, lam=lam, sign=sign)
    nk = np.diag([0.0, 1.0, 1.0, 1.0])
    I = np.eye(4)
    return h - (mu / 2) * (np.kron(nk, I) + np.kron(I, nk))


charges = [0, 1, 1, 1]
