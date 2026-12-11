"""Two decoupled copies of the project's d=2 c~2 candidate (four-term chain) as a d=4 NN bond, and the identity with
the range-3 sublattice doubling H = sum_i b_{i,i+2} on 2L qubits (qubit_range3_20261210 item 4).

  b = ((1+delta)/2) X(x)Y + ((1-delta)/2) Y(x)X + Z(x)Z - (h/2)(Z(x)1 + 1(x)Z),  delta = 3/16, h = 1.783
  d=4 bond:  h4 = b_{A_j A_{j+1}} + b_{B_j B_{j+1}}  (site j = qubit pair (A_j, B_j)).

Checks (exact identities, not evidence about c):
  (i)  ring spectrum of h4 at L equals the sum-set of two copies of the qubit ring spectrum at L (ground energy 2 E0^(2)(L));
  (ii) the range-3 qubit ring of 2L qubits with H = sum_i b_{i,i+2} has exactly the spectrum of the d=4 ring of L sites
       (blocking pairs (2j, 2j+1): even qubits form leg A, odd qubits leg B).
"""
import json
from clib import *
import scipy.sparse as sp

delta, hz = 3 / 16, 1.783
b = (1 + delta) / 2 * kron(X, Y) + (1 - delta) / 2 * kron(Y, X) + kron(Z, Z) - hz / 2 * (kron(Z, I2) + kron(I2, Z))
h4 = ladder_bond(b, b)


def qubit_ring_H(bond2, n, r):
    """Sparse H = sum_i bond2_{i, i+r} on a ring of n qubits (qubit i = bit i)."""
    N = 2 ** n
    H = sp.csr_matrix((N, N), dtype=complex)
    for i in range(n):
        j = (i + r) % n
        rows, cols, vals = [], [], []
        for s in range(N):
            a = (s >> i) & 1; c = (s >> j) & 1
            for a2 in range(2):
                for c2 in range(2):
                    v = bond2[a2 * 2 + c2, a * 2 + c]
                    if v != 0:
                        t = s & ~(1 << i) & ~(1 << j) | (a2 << i) | (c2 << j)
                        rows.append(t); cols.append(s); vals.append(v)
        H = H + sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    return H


if __name__ == '__main__':
    out = dict(bond_qubit=b.real.tolist(), bond_qubit_imag=b.imag.tolist())
    # (i) ground energies
    rows = []
    for L in (4, 6):
        E4 = min(lowspec(h4, L, nev=1))[0]
        E2 = np.linalg.eigvalsh(qubit_ring_H(b, L, 1).toarray())[0]
        rows.append(dict(L=L, E0_d4=E4, two_E0_qubit=2 * E2))
        print('L=%d  E0(d=4 ladder)=%.12f  2*E0(qubit chain)=%.12f' % (L, E4, 2 * E2))
    out['ground_energy_check'] = rows
    # (ii) full spectra, L=4 d=4 sites vs 8-qubit range-3 ring
    L = 4
    E4 = []
    for n in range(L):
        s = Sector(h4, 4, L, n); E4 += list(np.linalg.eigvalsh(s.dense()))
    Eq = np.linalg.eigvalsh(qubit_ring_H(b, 2 * L, 2).toarray())
    diff = float(np.abs(np.sort(E4) - Eq).max())
    print('spectrum(d=4 ring L=4) vs spectrum(range-3 ring of 8 qubits, H=sum b_{i,i+2}): max diff', diff)
    out['sublattice_doubling_full_spectrum_maxdiff_L4'] = diff
    # literal d=4 bond: Pauli content and coefficient ratios
    P = [I2, X, Y, Z]; names = 'IXYZ'
    terms = {}
    for i1 in range(4):
        for i2 in range(4):
            for i3 in range(4):
                for i4 in range(4):
                    op = kron(P[i1], P[i2], P[i3], P[i4])   # order A_j B_j A_{j+1} B_{j+1}
                    c = np.trace(op.conj().T @ h4) / 16
                    if abs(c) > 1e-12 and (i1, i2, i3, i4) != (0, 0, 0, 0):
                        terms[names[i1] + names[i2] + '|' + names[i3] + names[i4]] = round(float(c.real), 6)
    out['pauli_terms_AjBj|Aj1Bj1'] = terms
    print('Pauli terms (A_j B_j | A_{j+1} B_{j+1}):', terms)
    json.dump(out, open('data/cand2x.json', 'w'), indent=1)
