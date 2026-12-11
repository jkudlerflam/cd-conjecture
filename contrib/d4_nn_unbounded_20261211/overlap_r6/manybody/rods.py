"""Effective model for round 6 manybody: SU(n) fermions ("rods") on an L-site ring.

A rod is labelled by its left end x and a label a = 0..n-1; it covers sites x..x+s-1.  Two rods at separation
r = |x - y| < s overlap by j = s - r sites and pay V(r) (= U_j).  r = 0 is full overlap (like labels excluded by
Pauli; unlike labels pay V(0)).  Dynamics: label-blind NN hopping -t of the left end.  Passing = r going
through 0, so every V(r), |r| < s, must be finite for labels to move.

H = -t sum_{x,a} (c+_{x+1,a} c_{x,a} + h.c.) + sum_x sum_{r=1}^{s-1} sum_{a,b} V_r^{ab} n_{x,a} n_{x+r,b}
    + sum_x sum_{a<b} V_0^{ab} n_{x,a} n_{x,b}
V_r^{ab} = Vlike[r] if a == b else Vun[r].   Label-blind <=> Vlike == Vun (r >= 1).

Fermions: species-major Jordan-Wigner, boundary hop of species a carries (-1)^(N_a - 1).  stat='boson' drops it
(two-species hard-core bosons = same matrix on an open chain; on a ring this is the bosonic-passing model only
in the sense of a different twist -- see README).
Momentum: not resolved (Lanczos in the full label-content sector); translation eigenvalue of returned vectors
can be measured with `translate`.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import numpy as np, itertools
import numba as nb
import scipy.sparse as sp, scipy.sparse.linalg as sla
from math import comb


def masks(L, N):
    out = []
    for pos in itertools.combinations(range(L), N):
        m = 0
        for p in pos: m |= 1 << p
        out.append(m)
    return np.array(sorted(out), np.int64)


class Sector:
    def __init__(self, L, counts):
        self.L, self.counts, self.n = L, tuple(counts), len(counts)
        self.M = [masks(L, c) for c in counts]
        self.dims = np.array([len(m) for m in self.M], np.int64)
        self.strides = np.ones(self.n, np.int64)
        for a in range(self.n - 2, -1, -1):
            self.strides[a] = self.strides[a + 1] * self.dims[a + 1]
        self.D = int(np.prod(self.dims))
        self.rank = np.full((self.n, 1 << L), -1, np.int64)
        for a in range(self.n):
            self.rank[a, self.M[a]] = np.arange(len(self.M[a]))
        self.Mpad = np.zeros((self.n, self.dims.max()), np.int64)
        for a in range(self.n):
            self.Mpad[a, :self.dims[a]] = self.M[a]


@nb.njit(cache=True)
def _build(L, n, D, dims, strides, Mpad, rank, Vl, Vu, V0, t, sgn_bnd, s, pbc):
    # count upper bound on nnz
    nhop = 0
    for a in range(n):
        c = 0
        m0 = Mpad[a, 0]
        while m0:
            c += m0 & 1; m0 >>= 1
        nhop += 2 * min(c, L - c)
    rows = np.empty(D * nhop, np.int64); cols = np.empty(D * nhop, np.int64); vals = np.empty(D * nhop)
    diag = np.zeros(D)
    k = 0
    ms = np.empty(n, np.int64); idx = np.empty(n, np.int64)
    occ = np.zeros((n, L), np.int64)
    for I in range(D):
        rem = I
        for a in range(n):
            idx[a] = rem // strides[a]; rem = rem % strides[a]
            ms[a] = Mpad[a, idx[a]]
            for x in range(L):
                occ[a, x] = (ms[a] >> x) & 1
        e = 0.0
        for x in range(L):
            for a in range(n):
                if occ[a, x] == 0: continue
                for b in range(a + 1, n):
                    if occ[b, x]: e += V0
                for r in range(1, s):
                    if (not pbc) and x + r >= L: break
                    y = (x + r) % L
                    for b in range(n):
                        if occ[b, y]:
                            e += Vl[r] if a == b else Vu[r]
        diag[I] = e
        for a in range(n):
            for x in range(L):
                y = (x + 1) % L
                if (not pbc) and y == 0: continue
                if occ[a, x] != occ[a, y]:
                    nm = ms[a] ^ ((1 << x) | (1 << y))
                    J = I + (rank[a, nm] - idx[a]) * strides[a]
                    amp = -t
                    if y == 0: amp *= sgn_bnd[a]
                    rows[k] = J; cols[k] = I; vals[k] = amp; k += 1
    return rows[:k], cols[:k], vals[:k], diag


def hamiltonian(sec, s, U, t=1.0, Vlike=None, stat='fermi', V0=None, pbc=True):
    """U: array of V(r) for r = 0..s-1 (label-blind) or scalar (flat step).  Vlike overrides r>=1 for like pairs.
    V0 overrides r = 0 (unlike)."""
    U = np.broadcast_to(np.asarray(U, float), (s,)).copy() if np.ndim(U) == 0 else np.asarray(U, float)
    Vu = U.copy(); Vl = U.copy() if Vlike is None else np.asarray(Vlike, float)
    v0 = U[0] if V0 is None else V0
    sg = np.array([(-1.0) ** (c - 1) if stat == 'fermi' else 1.0 for c in sec.counts])
    r, c, v, d = _build(sec.L, sec.n, sec.D, sec.dims, sec.strides, sec.Mpad, sec.rank, Vl, Vu, float(v0), t, sg, s, pbc)
    H = sp.csr_matrix((v, (r, c)), shape=(sec.D, sec.D)) + sp.diags(d)
    return H


def lowest(H, k=1, tol=1e-10):
    if H.shape[0] <= 400:
        w, V = np.linalg.eigh(H.toarray()); return w[:k], V[:, :k]
    w, V = sla.eigsh(H, k=k, which='SA', tol=tol)
    o = np.argsort(w); return w[o], V[:, o]


def configs(sec):
    """occupation array occ[I, a, x]"""
    I = np.arange(sec.D)
    occ = np.zeros((sec.D, sec.n, sec.L), np.int8)
    rem = I.copy()
    for a in range(sec.n):
        ia = rem // sec.strides[a]; rem = rem % sec.strides[a]
        m = sec.M[a][ia]
        for x in range(sec.L):
            occ[:, a, x] = (m >> x) & 1
    return occ


def entropies(sec, psi, ells, occ=None):
    """fermionic entanglement entropy of the block of sites [0, l) (all labels) for each l in ells.
    Reorders modes to (A modes first) with the fermionic sign, then Schmidt-decomposes per charge sector."""
    if occ is None: occ = configs(sec)
    out = []
    n, L = sec.n, sec.L
    pw = (1 << np.arange(L)).astype(np.int64)
    for l in ells:
        nA = occ[:, :, :l].sum(2).astype(np.int64)  # (D, n)
        nB = occ[:, :, l:].sum(2).astype(np.int64)
        # sign: modes species-major; A-modes of species a are preceded by all B modes of species a' < a
        cumB = np.cumsum(nB, 1) - nB
        par = (nA * cumB).sum(1) & 1
        amp = psi * (1 - 2 * par)
        keyA = np.zeros(sec.D, np.int64); keyB = np.zeros(sec.D, np.int64)
        for a in range(n):
            keyA = keyA * (1 << l) + (occ[:, a, :l].astype(np.int64) * pw[:l]).sum(1)
            keyB = keyB * (1 << (L - l)) + (occ[:, a, l:].astype(np.int64) * pw[:L - l]).sum(1)
        sect = np.zeros(sec.D, np.int64)
        for a in range(n): sect = sect * (L + 1) + nA[:, a]
        S = 0.0
        for q in np.unique(sect):
            m = sect == q
            ua, ia = np.unique(keyA[m], return_inverse=True)
            ub, ib = np.unique(keyB[m], return_inverse=True)
            Mx = np.zeros((len(ua), len(ub)), psi.dtype)
            Mx[ia, ib] = amp[m]
            sv = np.linalg.svd(Mx, compute_uv=False) ** 2
            sv = sv[sv > 1e-14]
            S -= (sv * np.log(sv)).sum()
        out.append(S)
    return np.array(out)


def chord_c(S, ells, L):
    x = np.log(L / np.pi * np.sin(np.pi * np.asarray(ells) / L))
    p = np.polyfit(x, S, 1)
    return 3 * p[0]


def translate_index(sec):
    """index map I -> T(I), T shifts every rod by +1 (no sign; for diagnostics only on odd-N_a sectors)."""
    occ = configs(sec)
    J = np.zeros(sec.D, np.int64)
    for a in range(sec.n):
        m = (np.roll(occ[:, a, :], 1, axis=1).astype(np.int64) * (1 << np.arange(sec.L))).sum(1)
        J += sec.rank[a, m] * sec.strides[a]
    return J
