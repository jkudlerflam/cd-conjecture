"""Adversary's own ED toolkit for arbitrary d-state NN bonds (no teammate imports).
ring_H(h, L, d, basis=None): sparse ring Hamiltonian sum_j h_{j,j+1}, optionally restricted to a list of basis
states (integers in base d, site 0 most significant) closed under h (checked).
open_H: open chain.  nn_check(h,d): verify h is d^2 x d^2 Hermitian.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
import itertools

def nn_check(h, d=4, tol=1e-12):
    h = np.asarray(h)
    assert h.shape == (d*d, d*d), h.shape
    return np.abs(h - h.conj().T).max() < tol

def _digits(states, L, d):
    s = np.array(states, dtype=np.int64)
    D = np.zeros((len(s), L), dtype=np.int64)
    for k in range(L):
        D[:, L-1-k] = s % d; s = s // d
    return D

def build(h, L, d=4, basis=None, pbc=True, tol=1e-14, check_closed=True):
    h = np.asarray(h)
    if basis is None:
        basis = np.arange(d**L, dtype=np.int64)
    basis = np.asarray(basis, dtype=np.int64)
    idx = {int(b): i for i, b in enumerate(basis)} if len(basis) < d**L else None
    D = _digits(basis, L, d)
    pw = d ** np.arange(L-1, -1, -1, dtype=np.int64)
    rows, cols, vals = [], [], []
    bonds = [(j, (j+1) % L) for j in range(L if pbc else L-1)]
    nz = [(a, b) for a in range(d*d) for b in range(d*d) if abs(h[a, b]) > tol]
    for (i, j) in bonds:
        pair = D[:, i]*d + D[:, j]
        for col_pair in range(d*d):
            sel = np.where(pair == col_pair)[0]
            if len(sel) == 0: continue
            for (a, b) in nz:
                if b != col_pair: continue
                na, nb = divmod(a, d)
                new = basis[sel] + (na - D[sel, i])*pw[i] + (nb - D[sel, j])*pw[j]
                if idx is None:
                    r = new
                else:
                    r = np.array([idx.get(int(x), -1) for x in new])
                    if check_closed and (r < 0).any():
                        raise ValueError('basis not closed under h')
                rows.append(r); cols.append(sel); vals.append(np.full(len(sel), h[a, b]))
    N = len(basis)
    if not vals:
        return sp.csr_matrix((N, N))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))

def lowest(H, k=6):
    if H.shape[0] <= 3000:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(sla.eigsh(H, k=k, which='SA', tol=1e-10)[0])

def sector(L, d, charge, value):
    """basis states with sum_j charge[digit_j] == value"""
    out = []
    for s in range(d**L):
        q = 0; x = s
        for _ in range(L):
            q += charge[x % d]; x //= d
        if q == value: out.append(s)
    return np.array(out, dtype=np.int64)
