"""Adversary toolkit (round 4). Own code; imports nothing from teammates.

chain_H(bond, d, L, pbc, basis=None): sparse H from a d^2 x d^2 NN bond, optionally restricted to a list of basis
    configurations (integer codes, base d, site 0 most significant) closed under H.
sector_basis(d, L, charge): configurations with given values of a diagonal additive charge vector q[a] (tuple of arrays).
ent_profile(psi, d, L, basis): bipartite von Neumann entropies S(l), l=1..L-1, of a sector state.
fit_c(S, L, pbc, lmin): Calabrese-Cardy fit; returns c.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, itertools


def digits(x, d, L):
    out = np.zeros((len(x), L), dtype=np.int64)
    y = np.array(x, dtype=np.int64)
    for j in range(L - 1, -1, -1):
        out[:, j] = y % d
        y //= d
    return out


def sector_basis(d, L, qs, target):
    """qs: list of length-d integer arrays (charges per local state); target: tuple of totals."""
    confs = np.array(list(itertools.product(range(d), repeat=L)), dtype=np.int64) if d ** L < 3e7 else None
    keep = np.ones(len(confs), bool)
    for q, t in zip(qs, target):
        keep &= np.asarray(q)[confs].sum(1) == t
    confs = confs[keep]
    pw = d ** np.arange(L - 1, -1, -1)
    return confs @ pw


def chain_H(bond, d, L, pbc=False, basis=None, tol=1e-14):
    bond = np.asarray(bond)
    if basis is None:
        basis = np.arange(d ** L, dtype=np.int64)
    basis = np.sort(np.asarray(basis, dtype=np.int64))
    D = len(basis)
    conf = digits(basis, d, L)
    pw = d ** np.arange(L - 1, -1, -1)
    rows, cols, vals = [], [], []
    bonds = [(j, j + 1) for j in range(L - 1)] + ([(L - 1, 0)] if pbc and L > 2 else [])
    nz = [(np.nonzero(np.abs(bond[:, c]) > tol)[0], c) for c in range(d * d)]
    for (i, j) in bonds:
        cin = conf[:, i] * d + conf[:, j]
        for c in range(d * d):
            idx = np.nonzero(cin == c)[0]
            if len(idx) == 0:
                continue
            for r in nz[c][0]:
                a, b = divmod(r, d)
                new = basis[idx] + (a - conf[idx, i]) * pw[i] + (b - conf[idx, j]) * pw[j]
                pos = np.searchsorted(basis, new)
                pos[pos >= D] = D - 1
                ok = basis[pos] == new
                if not ok.all():
                    raise ValueError("basis not closed")
                rows.append(pos); cols.append(idx); vals.append(np.full(len(idx), bond[r, c]))
    if not rows:
        return sp.csr_matrix((D, D))
    H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
    return H


def lowest(H, k=4):
    if H.shape[0] <= 1500:
        w, v = np.linalg.eigh(H.toarray())
        return w[:k], v[:, :k]
    w, v = sla.eigsh(H, k=k, which='SA', tol=1e-10)
    o = np.argsort(w)
    return w[o], v[:, o]


def ent_profile(psi, d, L, basis=None):
    full = np.zeros(d ** L, dtype=complex)
    if basis is None:
        full[:] = psi
    else:
        full[np.asarray(basis)] = psi
    S = []
    for l in range(1, L):
        M = full.reshape(d ** l, d ** (L - l))
        s = np.linalg.svd(M, compute_uv=False)
        p = s ** 2; p = p[p > 1e-15]
        S.append(-(p * np.log(p)).sum())
    return np.array(S)


def fit_c(S, L, pbc=True, lmin=2):
    l = np.arange(1, L)
    x = np.log(np.sin(np.pi * l / L) * L / np.pi)
    m = (l >= lmin) & (l <= L - lmin)
    A = np.vstack([x[m], np.ones(m.sum())]).T
    k = np.linalg.lstsq(A, S[m], rcond=None)[0][0]
    return 3 * k if pbc else 6 * k


def multiset_basis(d, L, counts):
    """All configurations with exactly counts[s] sites in local state s (sum counts = L); codes base d, site 0 MSB."""
    assert sum(counts) == L
    out = []
    cur = []
    c = list(counts)
    def rec(pos, code):
        if pos == L:
            out.append(code); return
        for s in range(d):
            if c[s]:
                c[s] -= 1; rec(pos + 1, code * d + s); c[s] += 1
    rec(0, 0)
    return np.array(sorted(out), dtype=np.int64)
