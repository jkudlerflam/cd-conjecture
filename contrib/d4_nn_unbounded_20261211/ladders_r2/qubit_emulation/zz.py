"""Shared tools for the zig-zag qubit emulation of the residue ladder.

* ring_H(n, terms): sparse literal qubit Hamiltonian from candidates/r2_qubit_residue_zigzag.qubit_terms
  (qubit j = bit j of the basis index).
* eff_zigzag(L, q, tauR, tauD, mu, W_R, W_D): leading model of the zig-zag ladder with independent rung (A_x-B_x)
  and diagonal (B_x-A_{x+1}) hops, on L rungs (2L qubits). Basis: pairs (a, b) of leading-model leg states
  (contrib/qubit_resonant_liquids_20261116/leading.py, shifted so H_leg >= 0). Particle number is conserved;
  residue content is conserved only if tauD = W_D... = 0 (see README).
"""
import sys
from pathlib import Path
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'candidates'))
sys.path.insert(0, str(ROOT / 'constructions_quantum'))
import r2_qubit_residue_zigzag as ZZ          # noqa: E402
from ladder_eff import leg, LD                # noqa: E402


def ring_H(n, terms):
    dim = 1 << n
    idx = np.arange(dim)
    H = sparse.csr_matrix((dim, dim))
    for c, pos, M in terms:
        k = len(pos)
        loc = np.zeros(dim, dtype=np.int64)
        for i, p in enumerate(pos):
            loc |= ((idx >> p) & 1) << (k - 1 - i)
        base = idx.copy()
        for p in pos:
            base &= ~(1 << p)
        rows, cols, vals = [], [], []
        for rr in range(2 ** k):
            for cc in range(2 ** k):
                v = M[rr, cc]
                if v == 0:
                    continue
                sel = idx[loc == cc]
                new = base[loc == cc].copy()
                for i, p in enumerate(pos):
                    new |= ((rr >> (k - 1 - i)) & 1) << p
                rows.append(new); cols.append(sel); vals.append(np.full(len(sel), c * v))
        if rows:
            H = H + sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                      shape=(dim, dim)).tocsr()
    return H.tocsr()


def bits(s, L):
    return [j for j in range(L) if s >> j & 1]


def eff_zigzag(L, q, tauR, tauD, mu=0.0, WR=0.0, WD=0.0, N=None, legstates=None, lam=0.0):
    """Leading zig-zag ladder model. Returns basis list [(a,b)], sparse H (units of r^6 coefficient).
    lam: optional same-leg same-residue repulsion lam*D_m on each leg (as in round-1 scan_lam)."""
    m = LD.parameters(q)['m']
    st, Hl = legstates if legstates is not None else leg(L, q)
    idx = {s: i for i, s in enumerate(st)}
    B = [(a, b) for a in st for b in st if N is None or bin(a).count('1') + bin(b).count('1') == N]
    pos = {p: i for i, p in enumerate(B)}
    Hl = Hl.tocsr()
    rows, cols, vals = [], [], []
    full = (1 << L) - 1
    for c, (a, b) in enumerate(B):
        ia, ib = idx[a], idx[b]
        for k in range(Hl.indptr[ia], Hl.indptr[ia + 1]):
            r_ = pos.get((st[Hl.indices[k]], b))
            if r_ is not None:
                rows.append(r_); cols.append(c); vals.append(Hl.data[k])
        for k in range(Hl.indptr[ib], Hl.indptr[ib + 1]):
            r_ = pos.get((a, st[Hl.indices[k]]))
            if r_ is not None:
                rows.append(r_); cols.append(c); vals.append(Hl.data[k])
        nab = bin(a).count('1') + bin(b).count('1')
        bsh = ((b << 1) | (b >> (L - 1))) & full          # B_x moved to x+1: diagonal partner of A_{x+1}
        d = -mu * nab + WR * bin(a & b).count('1') + WD * bin(a & bsh).count('1')
        if lam:
            d += lam * (LD.dr(a, L, m) + LD.dr(b, L, m))
        rows.append(c); cols.append(c); vals.append(d)
        for j in range(L):
            # rung A_j -> B_j
            if (a >> j & 1) and not (b >> j & 1) and tauR:
                r_ = pos.get((a ^ (1 << j), b | (1 << j)))
                if r_ is not None:
                    rows += [r_, c]; cols += [c, r_]; vals += [tauR, tauR]
            # diagonal B_j -> A_{j+1}
            k2 = (j + 1) % L
            if (b >> j & 1) and not (a >> k2 & 1) and tauD:
                r_ = pos.get((a | (1 << k2), b ^ (1 << j)))
                if r_ is not None:
                    rows += [r_, c]; cols += [c, r_]; vals += [tauD, tauD]
    H = sparse.coo_matrix((vals, (rows, cols)), shape=(len(B), len(B))).tocsr()
    return B, H


def content(a, b, L, m):
    c = [0] * m
    for j in bits(a, L) + bits(b, L):
        c[j % m] += 1
    return tuple(c)
