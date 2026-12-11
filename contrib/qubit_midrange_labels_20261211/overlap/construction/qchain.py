"""Literal one-site-invariant qubit chain built from pattern terms.

A term is (in_bits, out_bits, amp) with in_bits/out_bits strings over {0,1} of equal length w (window, leftmost
qubit first).  H = sum_x sum_terms amp |out>_x <in|_x, placed at every x (ring: all x mod L; open: x <= L-w).
Hermiticity is the caller's job (give both directions).  Diagonal terms have in == out.
States are ints, bit x = qubit x.  Used by ed_hub2.py and ed_swapn.py.
"""
import numpy as np, scipy.sparse as sp
from collections import deque


def _enc(bits):
    v = 0
    for i, b in enumerate(bits):
        if b == '1': v |= 1 << i
    return v


class Chain:
    def __init__(self, terms, L, pbc=True):
        self.L, self.pbc = L, pbc
        self.terms = [(len(a), _enc(a), _enc(b), complex(c)) for a, b, c in terms]
        self.R = max(t[0] for t in self.terms)
        self.full = (1 << L) - 1

    def act(self, s):
        """list of (s', amp) for H|s>."""
        L, out = self.L, []
        s2 = s | (s << L)
        for x in range(L if self.pbc else 0):
            pass
        xs = range(L) if self.pbc else None
        for (w, vin, vout, a) in self.terms:
            m = (1 << w) - 1
            rng = range(L) if self.pbc else range(L - w + 1)
            d = vin ^ vout
            for x in rng:
                if ((s2 >> x) & m) == vin:
                    if d:
                        dd = d << x
                        dd = (dd & self.full) | (dd >> L)
                        out.append((s ^ dd, a))
                    else:
                        out.append((s, a))
        return out

    def sector(self, seeds):
        """BFS closure of seeds under H; returns (basis list, index dict, sparse H, leaked) ."""
        idx, basis, q = {}, [], deque()
        for s in seeds:
            if s not in idx:
                idx[s] = len(basis); basis.append(s); q.append(s)
        rows, cols, vals = [], [], []
        while q:
            s = q.popleft(); j = idx[s]
            for s1, a in self.act(s):
                if s1 not in idx:
                    idx[s1] = len(basis); basis.append(s1); q.append(s1)
                rows.append(idx[s1]); cols.append(j); vals.append(a)
        D = len(basis)
        H = sp.csr_matrix((vals, (rows, cols)), shape=(D, D))
        return basis, idx, H

    def full_matrix(self):
        rows, cols, vals = [], [], []
        for s in range(1 << self.L):
            for s1, a in self.act(s):
                rows.append(s1); cols.append(s); vals.append(a)
        N = 1 << self.L
        return sp.csr_matrix((vals, (rows, cols)), shape=(N, N))


def lowest(H, k=6):
    D = H.shape[0]
    if D <= 1500:
        return np.sort(np.linalg.eigvalsh(H.toarray()))[:k]
    import scipy.sparse.linalg as sla
    return np.sort(sla.eigsh(H, k=min(k, D - 2), which='SA', return_eigenvectors=False))
