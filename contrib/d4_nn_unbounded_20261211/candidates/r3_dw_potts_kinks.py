"""r3_dw_potts_kinks: literal d = 4 Potts-kink bond (CONTROL; labels_r3/domain_types).  Claude Opus 5.5, 2026-12-11.

bond(n=4, J=1.0, Gamma=0.05, P=10.0) -> 16x16, basis |a>|b>, index 4a+b.
  h = -J sum_{a<n} |aa><aa|                      (n degenerate uniform phases a = 0..n-1; a kink costs J)
      - (Gamma/2) (X_n (x) 1 + 1 (x) X_n)         (X_n = all-ones minus identity on the n phase states)
      + (P/2) (Pi_inert (x) 1 + 1 (x) Pi_inert)   (states a >= n inert, only for n < 4)
Family parameter n = number of degenerate phases.  It is bounded by d = 4: there is no family.
Hierarchy: Gamma << J (kink number conserved to first order).  Ratio of nonzero coefficients J : Gamma.

Expected effective model [proved, standard degenerate perturbation theory; checked numerically in
labels_r3/domain_types/check_literal.py]: in the band of N kinks, E = -J(L - N) + H_eff + O(Gamma^2/J), with
H_eff = effmodel_kinks.phi_hamiltonian(n, L, N, 'potts', t=Gamma, sign=-1): kinks hop with amplitude -Gamma and
a length-1 domain between two kinks is recoloured among the colours that keep the kink number (amplitude -Gamma).
In kink variables s = phi_{j+1} - phi_j mod n this is the NN chain effmodel_kinks.kink_bond(n, 'potts', sign=-1)
(exact, up to a Z_n flux sector).

CAVEAT: these bands are EXCITED.  The ground state is the N = 0 ordered state for Gamma << J; at Gamma ~ J the
chain is the n-state quantum Potts chain (c = 1/2, 4/5, 1 for n = 2, 3, 4 at its critical point).  Kink number is
not protected by a symmetry, so a finite-density kink liquid is not a ground state of this bond.  Use as a control.
"""
import numpy as np


def bond(n=4, J=1.0, Gamma=0.05, P=10.0):
    assert 2 <= n <= 4
    d = 4
    I = np.eye(d)
    X = np.zeros((d, d)); X[:n, :n] = 1 - np.eye(n)
    Pin = np.diag([0.0] * n + [1.0] * (d - n))
    h = np.zeros((16, 16))
    for a in range(n):
        h[a * d + a, a * d + a] -= J
    h += -(Gamma / 2) * (np.kron(X, I) + np.kron(I, X)) + (P / 2) * (np.kron(Pin, I) + np.kron(I, Pin))
    return h
