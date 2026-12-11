"""walls_ab_pair_d4: literal d=4 port of the d=7/d=8 wall mechanism (CONTROL candidate).

Workstream constructions_walls (see ../constructions_walls/D4_PORT.md). Claude Opus 5.5, 2026-12-11.

Local basis (d=4): 0, 1 (frozen data bits; the effective fermion is `1`), A (empty reading carrier),
B (full reading carrier).  Two-site index = 4*x + y for the ordered pair (x, y).

Bond terms (each with Hermitian conjugate):
  * carrier walk  A b <-> b A  amplitude -w*(-1)^b ;  B b <-> b B  amplitude -w      (b = 0, 1)
  * reading       A 1 <-> B 0  amplitude g                (the d=8 conversion)
  * wall = bound carrier pair: diagonal -V on AB and BA, +U on AA and BB
  * wall resonance AB <-> BA  amplitude -J
  * on-site (split equally between the two bonds of a site): eps_c on A and B, -mu on 1
  * weak imaginary data exchange  i*chi (|10><01| - |01><10|)   (pair-sum control of the d=8 bond)
Exact conserved charges: N_c = #A + #B and N_f = #1 + #B.  Wall positions are NOT conserved.

The pair source is dissociation of a wall: A leaves into one cell and B into the other.  There is no
traversal (express) letter, so the readout of the left cell starts at its right end (mirror-reflected).

EXPECTED c: small, bounded in the cell size.  Reasons: (i) SIGNATURE.md Theorem 1: the reflected readout forces at
most 1-2 Fermi pairs at any cell size n; (ii) walls move at second order (~ w^2/V), much faster than the data transfer,
so the walls form a mobile hard-core gas (one c=1 mode) rather than a fixed cell lattice.  Prediction:
c in {1, 2} at generic points, no growth with wall density.  Use it as a control for the scoring pipeline, not as
a counterexample candidate.
ASSUMPTIONS for the intended regime: w, g << eps_c, V; work at fixed N_c = 2L/(n+3) (one wall per n+3 sites)
and N_f near half the data sites; the bond does not select the wall spacing.
SANITY [numerical]: default couplings, ring L=10, sector N_c=2, N_f=4 (9450 states): ground energy 0.41594,
weight 0.982 on configurations containing an adjacent AB/BA pair, i.e. the wall is a bound pair as intended.
"""
import numpy as np

IDX = {'0': 0, '1': 1, 'A': 2, 'B': 3}


def _ket(x, y):
    v = np.zeros(16)
    v[4*IDX[x] + IDX[y]] = 1.0
    return v


def bond(w=0.3, g=0.3, V=4.0, U=8.0, J=0.5, eps_c=2.5, mu=0.0, chi=0.0):
    H = np.zeros((16, 16), dtype=complex)

    def hop(a, b, amp):  # amp * |a><b| + h.c. ; a, b two-letter strings
        ka, kb = _ket(*a), _ket(*b)
        H[:, :] += amp*np.outer(ka, kb) + np.conj(amp)*np.outer(kb, ka)

    for b in '01':
        sA = (-1)**int(b)
        hop('A'+b, b+'A', -w*sA)
        hop('B'+b, b+'B', -w)
    hop('B0', 'A1', g)
    hop('BA', 'AB', -J)
    hop('10', '01', 1j*chi)
    for p, e in [('AB', -V), ('BA', -V), ('AA', U), ('BB', U)]:
        k = _ket(*p)
        H += e*np.outer(k, k)
    onsite = np.diag([0.0, -mu, eps_c, eps_c]).astype(complex)
    H += 0.5*(np.kron(onsite, np.eye(4)) + np.kron(np.eye(4), onsite))
    assert np.allclose(H, H.conj().T)
    return H


if __name__ == '__main__':
    H = bond()
    print('hermitian:', np.allclose(H, H.conj().T), ' nonzero entries:', int((np.abs(H) > 1e-12).sum()))
