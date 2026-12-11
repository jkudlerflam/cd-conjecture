"""Compare the literal ladder of two q=1 rank-one parents plus r^6 rung terms with the leading model.

Leg bond: |psi><psi|, psi=(q r^2,-r,r,1) in basis 00,01,10,11 (unnormalized projector, the exact parent of
contrib/qubit_resonance_hierarchy_20261116). Ladder: H = sum_x [P_A(x,x+1) + P_B(x,x+1)]
 + r^6 sum_x [tau (s+_A s-_B + h.c.) - mu (n_A+n_B) + W n_A n_B]_x.
"""
import sys, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from ladder_eff import ladder_H, leg, compositions, LD

def op_chain(nq, terms):
    """terms: list of (coef, {qubit: 2x2})"""
    H = sparse.csr_matrix((1 << nq, 1 << nq), dtype=complex)
    for c, ops in terms:
        M = sparse.identity(1, format='csr', dtype=complex)
        for j in range(nq - 1, -1, -1):   # qubit j is bit j; kron with highest first
            M = sparse.kron(M, sparse.csr_matrix(ops.get(j, np.eye(2))), format='csr')
        H = H + c * M
    return H

def two_site(nq, i, j, h4):
    """h4 in basis |a_i a_j>, a=bit."""
    dim = 1 << nq; rows = []; cols = []; vals = []
    for s in range(dim):
        a, b = (s >> i) & 1, (s >> j) & 1
        col = 2 * a + b
        base = s & ~((1 << i) | (1 << j))
        for row in range(4):
            v = h4[row, col]
            if v != 0:
                rows.append(base | ((row >> 1) << i) | ((row & 1) << j)); cols.append(s); vals.append(v)
    return sparse.coo_matrix((vals, (rows, cols)), shape=(dim, dim)).tocsr()

def ladder_micro(L, r, q, tau, mu=0.0, W=0.0, legs=2):
    psi = np.array([q * r * r, -r, r, 1.0])
    P = np.outer(psi, psi)
    nq = legs * L
    H = sparse.csr_matrix((1 << nq, 1 << nq))
    for l in range(legs):
        for x in range(L):
            H = H + two_site(nq, l * L + x, l * L + (x + 1) % L, P)
    if legs == 2:
        hop = np.zeros((4, 4)); hop[1, 2] = hop[2, 1] = 1.0   # |01><10| + h.c. on (A_x,B_x)
        loc = np.diag([0, -mu, -mu, -2 * mu + W])
        for x in range(L):
            H = H + r ** 6 * two_site(nq, x, L + x, tau * hop + loc)
    return H.tocsr()

if __name__ == '__main__':
    L = int(sys.argv[1]); tau = float(sys.argv[2]); legs = int(sys.argv[3])
    q = 1
    if legs == 1:
        st, Hl = leg(L, q)
        eff = np.sort(np.linalg.eigvalsh(Hl.toarray()))
    else:
        ls = leg(L, q)
        eff = []
        for N in range(0, 2 * (L // 4) + 1):
            for c in compositions(N, 4):
                B, H = ladder_H(L, q, c, tau, legstates=ls)
                if B: eff += list(np.linalg.eigvalsh(H.toarray()))
        eff = np.sort(eff)
    k = len(eff)
    for r in (0.12, 0.06):
        H = ladder_micro(L, r, q, tau, legs=legs)
        if H.shape[0] <= 4096:
            ev = np.sort(np.linalg.eigvalsh(H.toarray()))[:k]
        else:
            ev = np.sort(eigsh(H, k=k + 4, which='SA', tol=1e-12)[0])[:k]
        d = ev / r ** 6 - eff
        print('r', r, 'dim_eff', k, 'max|E/r^6 - eff|', np.abs(d).max(), 'gap to next/r^6',
              (np.sort(eigsh(H, k=k + 2, which='SA')[0])[k] / r ** 6) if H.shape[0] > 4096 else np.sort(np.linalg.eigvalsh(H.toarray()))[k] / r ** 6)
    print('eff low', np.round(eff[:12], 4))
