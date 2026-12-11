"""Effective leading model of the two-leg ladder of resonant rank-one qubit parents.

Each leg is the q=1 (m=4) or q=3 (m=3) leading model of
contrib/qubit_resonant_liquids_20261116/leading.py (shifted, H_leg >= 0).
The ladder adds a rung hop tau*(s+_A s-_B + h.c.) compressed to the leg manifolds,
a chemical potential -mu*N, and optional rung density terms.
Residue content (number of particles with x = a mod m, summed over legs) is conserved.
"""
import sys, itertools
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'qubit_resonant_liquids_20261116'))
import leading as LD


def leg(L, q, Nmax=None):
    m = LD.parameters(q)['m']
    if Nmax is None:
        sts = LD.basis(L, q)
    else:
        sts = np.concatenate([LD.basis(L, q, n) for n in range(min(Nmax, L // m) + 1)])
    states, H = LD.matrix(L, q, states=sts, shift=True)
    return [int(s) for s in states], H.real.tocsr()


def bits(s, L):
    return [j for j in range(L) if s >> j & 1]


def content(sA, sB, L, m):
    c = [0] * m
    for j in bits(sA, L) + bits(sB, L):
        c[j % m] += 1
    return tuple(c)


def fsign(s, s2, other, L, legname, bc):
    """Jordan-Wigner sign for a leg hop s->s2 with snake order (x,A)<(x,B)<(x+1,A).
    Fermions on the full ladder; bc=+1/-1 periodic/antiperiodic for the fermions."""
    j, k = [i for i in range(L) if ((s ^ s2) >> i) & 1]
    # snake index: A_x -> 2x, B_x -> 2x+1
    off = 0 if legname == 'A' else 1
    p1, p2 = 2 * j + off, 2 * k + off
    lo, hi = min(p1, p2), max(p1, p2)
    occ = []
    for x in range(L):
        if (s >> x) & 1 and x not in (j, k): occ.append(2 * x + off)
        if (other >> x) & 1: occ.append(2 * x + 1 - off)
    n_between = sum(1 for p in occ if lo < p < hi)
    sign = (-1) ** n_between
    # a hop is "wrapping" if its natural direction crosses the boundary: |j-k| > L/2
    if abs(j - k) > L // 2:
        ntot = bin(s).count('1') + bin(other).count('1')
        sign *= (-1) ** (ntot - 1) * bc   # moving across the boundary passes all other particles
    return sign


def ladder_basis(L, q, cont):
    m = LD.parameters(q)['m']
    st, _ = leg(L, q)
    out = [(a, b) for a in st for b in st if content(a, b, L, m) == cont]
    return out


def ladder_H(L, q, cont, tau, mu=0.0, W=0.0, legstates=None, lam=0.0, W1=0.0, fermion=0):
    """W: rung repulsion W*n_A,x n_B,x (a literal on-site d=4 term)."""
    m = LD.parameters(q)['m']
    st, Hl = legstates if legstates is not None else leg(L, q)
    idx = {s: i for i, s in enumerate(st)}
    from collections import defaultdict
    byc = defaultdict(list)
    for a in st:
        ca = [0] * m
        for j in bits(a, L): ca[j % m] += 1
        byc[tuple(ca)].append(a)
    B = []
    for ca, la in byc.items():
        cb = tuple(x - y for x, y in zip(cont, ca))
        if min(cb) < 0 or cb not in byc: continue
        B += [(a, b) for a in la for b in byc[cb]]
    pos = {p: i for i, p in enumerate(B)}
    Hl = Hl.tocsr()
    rows, cols, vals = [], [], []
    for c, (a, b) in enumerate(B):
        ia, ib = idx[a], idx[b]
        # leg A
        for k in range(Hl.indptr[ia], Hl.indptr[ia + 1]):
            a2 = st[Hl.indices[k]]; v = Hl.data[k]
            r = pos.get((a2, b))
            if r is not None:
                if fermion and a2 != a: v = v * fsign(a, a2, b, L, 'A', fermion)
                rows.append(r); cols.append(c); vals.append(v)
        for k in range(Hl.indptr[ib], Hl.indptr[ib + 1]):
            b2 = st[Hl.indices[k]]; v = Hl.data[k]
            r = pos.get((a, b2))
            if r is not None:
                if fermion and b2 != b: v = v * fsign(b, b2, a, L, 'B', fermion)
                rows.append(r); cols.append(c); vals.append(v)
        N = bin(a).count('1') + bin(b).count('1')
        rows.append(c); cols.append(c); vals.append(-mu * N + W * bin(a & b).count('1') + lam * (LD.dr(a, L, m) + LD.dr(b, L, m))
                     + W1 * (bin(a & (((b << 1) | (b >> (L - 1))) & ((1 << L) - 1))).count('1') + bin(b & (((a << 1) | (a >> (L - 1))) & ((1 << L) - 1))).count('1')))
        # rung hops
        for j in range(L):
            if (a >> j & 1) and not (b >> j & 1):
                r = pos.get((a ^ (1 << j), b | (1 << j)))
                if r is not None:
                    rows += [r, c]; cols += [c, r]; vals += [tau, tau]
    H = sparse.coo_matrix((vals, (rows, cols)), shape=(len(B), len(B))).tocsr()
    return B, H


def lowest(H, k=1):
    n = H.shape[0]
    if n <= 400:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA')[0])


def compositions(N, m):
    for c in itertools.product(range(N + 1), repeat=m):
        if sum(c) == N:
            yield c
