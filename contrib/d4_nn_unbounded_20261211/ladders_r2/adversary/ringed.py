"""Adversary tool: sparse ring Hamiltonians for (a) a d^2 x d^2 NN bond on L sites, (b) a qubit range-k term on n
qubits, with optional projection onto a U(1) (particle-number) sector. Independent of teammates' code."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh

def ring_from_local(h, d, L, k):
    """h: (d^k x d^k) local term acting on sites (i..i+k-1) mod L, summed over i. Returns sparse d^L matrix."""
    dim = d**L
    idx = np.arange(dim)
    digits = np.array([(idx // d**(L-1-j)) % d for j in range(L)])  # site 0 most significant
    H = sp.csr_matrix((dim, dim), dtype=complex)
    hs = sp.coo_matrix(h)
    rows, cols, vals = [], [], []
    for i in range(L):
        sites = [(i+j) % L for j in range(k)]
        loc = np.zeros(dim, dtype=np.int64)
        for s in sites: loc = loc*d + digits[s]
        rest = idx.copy()
        for s in sites: rest = rest - digits[s]*d**(L-1-s)
        # for each nonzero h[a,b]: states with loc==b map to rest + digits(a)
        for a, b, v in zip(hs.row, hs.col, hs.data):
            sel = np.nonzero(loc == b)[0]
            add = np.zeros(1, dtype=np.int64)[0]
            aa = a; ad = 0
            for s in reversed(sites):
                ad += (aa % d) * d**(L-1-s); aa //= d
            rows.append(rest[sel] + ad); cols.append(sel); vals.append(np.full(len(sel), v))
    r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals)
    return sp.coo_matrix((v, (r, c)), shape=(dim, dim)).tocsr()

def number_op_diag(d, L, nfun):
    idx = np.arange(d**L); tot = np.zeros(d**L)
    for j in range(L): tot += nfun((idx // d**(L-1-j)) % d)
    return tot

def lowest(H, k=6, sel=None):
    if sel is not None: H = H[sel][:, sel]
    if H.shape[0] <= 2000: return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA', tol=1e-12)[0])
