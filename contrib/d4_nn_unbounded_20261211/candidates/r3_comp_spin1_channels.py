"""r3_comp_spin1_channels: SU(2)-symmetric d = 4 chain of hard-core spin-1 objects (vacancy + spin-1 multiplet).
CONTROL / largest member of the "Pauli-channel" class at d = 4.  Workstream labels_r3/composites
(../labels_r3/composites/README.md).  Claude Opus 5.5, 2026-12-11.

Local basis (d = 4): 0 = vacancy, 1,2,3 = spin-1 states m = +1, 0, -1.  Two-site index 4*a + b (a at x, b at x+1).
SU(2) acts as 0 (+) 1 on each site.

Bond (all terms SU(2)-invariant):
  h = -t * sum_m (|0 m><m 0| + h.c.) * sgn          hopping; by Schur's lemma the only SU(2)-invariant 0<->1 transfer,
                                                     i.e. LABEL-BLIND (same amplitude for every m);
                                                     sgn = -1 on the fermion-fermion part below (stat='fermi')
      + sum_J e_J Pi_J   on two occupied sites    contact channels J = 0, 1, 2 (degree <= 2 in S_x.S_{x+1}: lemma C2)
      - (mu/2)(n_x + n_{x+1})
stat='fermi' means the spin-1 objects are fermions (Jordan–Wigner with the local parity n_x; for a NN chain of
hard-core objects the only effect is the sign of the occupied-pair exchange, which is folded into the e_J).

Special points [proved, see README C3]:
  * Pauli choice e_1 = -w, e_0 = e_2 = 0:  contact = (w/2)(P - 1) on occupied pairs (P = flavour swap), i.e. the
    SU(3) t-J model with exchange J = w/2 and NN density term -w/2 n n.  At w = 2t, stat='fermi' it equals
    -(graded permutation) - (1/2)... up to diagonal one-site terms: Sutherland's SU(3|1) point, c = 3 (1 charge + 2
    label) [read: Sutherland 1975; Schlottmann].  n = 3 labels, no family parameter: at d = 4 a point object
    carries at most 3 labels.
  * Ferro choice e_2 = -V < 0 (large): objects bind into ferromagnetic clusters of k objects, spin S = k, 2k+1 labels,
    which hop label-blindly (Schur) but merge (superadditivity) and prefer the like (J = 2S) channel at contact
    (README C4): requirement (1) (size) and (2') both fail.
EXPECTED c: 3 at the Pauli point (generic filling); not growing; control for README C3/C4.
Parameters: t=1, w=2 (e = (0,-w,0)), mu=0.
"""
import numpy as np


def _spin1():
    s = np.sqrt(2.0)
    Sp = np.array([[0, s, 0], [0, 0, s], [0, 0, 0]])   # basis m=+1,0,-1
    Sz = np.diag([1.0, 0, -1])
    Sx = (Sp + Sp.T) / 2; Sy = (Sp - Sp.T) / 2j
    return Sx, Sy, Sz


def channel_projectors():
    Sx, Sy, Sz = _spin1()
    X = np.real(np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz))
    xs = {J: 0.5 * (J * (J + 1) - 4) for J in (0, 1, 2)}
    I = np.eye(9); Pi = {}
    for J in xs:
        M = I.copy()
        for K in xs:
            if K != J:
                M = M @ (X - xs[K] * I) / (xs[J] - xs[K])
        Pi[J] = M
    return Pi


def bond(n=3, t=1.0, e=(0.0, -2.0, 0.0), mu=0.0, stat='fermi'):
    """n is fixed to 3 (labels per object at d = 4); kept for the bond(n, ...) interface."""
    assert n == 3
    h = np.zeros((16, 16))
    for m in (1, 2, 3):
        h[4 * 0 + m, 4 * m + 0] += -t       # |0 m> <- |m 0>
        h[4 * m + 0, 4 * 0 + m] += -t
    Pi = channel_projectors()
    C = sum(e[J] * Pi[J] for J in (0, 1, 2))   # 9x9 on (m, m')
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    h[4 * (a + 1) + (b + 1), 4 * (c + 1) + (d + 1)] += C[3 * a + b, 3 * c + d]
    occ = np.array([0, 1, 1, 1.0])
    h += np.diag(-(mu / 2) * (np.kron(occ, np.ones(4)) + np.kron(np.ones(4), occ)))
    return h


if __name__ == '__main__':
    h = bond()
    assert np.allclose(h, h.T)
    # SU(2) invariance: total S^a on the two sites commutes with h
    Sx, Sy, Sz = _spin1()
    def emb(o):
        O = np.zeros((4, 4), complex); O[1:, 1:] = o; return O
    for o in (Sx, Sy, Sz):
        T = np.kron(emb(o), np.eye(4)) + np.kron(np.eye(4), emb(o))
        assert np.allclose(T @ h, h @ T)
    # Pauli point = (w/2)(P - 1) on occupied pairs
    P = np.zeros((9, 9))
    for a in range(3):
        for b in range(3):
            P[3 * b + a, 3 * a + b] = 1
    occ_idx = [4 * (a + 1) + (b + 1) for a in range(3) for b in range(3)]
    assert np.allclose(h[np.ix_(occ_idx, occ_idx)], (2.0 / 2) * (P - np.eye(9)))
    print('r3_comp_spin1_channels: Hermitian, SU(2)-invariant, Pauli point = (w/2)(P-1) on occupied pairs: OK')
