"""Leading effective model of the two-leg residue ladder with general inter-leg contact terms.

Claude Opus 5.5, round 2 "mixing" workstream, 2026-12-11.

Each leg: the exact leading (order r^6) model of the period-m rank-one qubit parent, m=4 (q=1, t=1) or m=3
(q=3, t=128/3), shifted so H_leg >= 0 (contrib/qubit_resonant_liquids_20261116/leading.py, imported as LD).
Inter-leg terms (all literal d=4 NN terms of order r^6, compressed on the leg blockade manifold, so exact at
leading order):
  tau  * sum_x (s+_A s-_B + h.c.)(x)               rung hop (residue preserving)
  W    * sum_x n_A(x) n_B(x)                       rung contact   (only like-residue pairs can touch)
  Vp   * sum_x n_A(x) n_B(x+1)                     diagonal contact (residue(B) = residue(A)+1)
  Vm   * sum_x n_B(x) n_A(x+1)                     diagonal contact (residue(A) = residue(B)+1)
  X    * sum_x [A(x)B(x+1) <-> B(x)A(x+1)]         plaquette pair exchange (residue preserving; ring exchange)
  -mu * N
Optional lam*D_m on each leg (NOT a literal NN term; phenomenological, for comparison with round 1).
All residue contents (n_0..n_{m-1}) summed over legs are conserved.

API:
  legdata(L, q)                -> (leg states list, leg H csr) ; reuse across calls
  build(L, q, content, pars, legs=None) -> (basis list of (a,b), H csr)
  pars: dict with keys tau, W, Vp, Vm, X, mu, lam (missing = 0)
  lowest(H, k)
"""
import sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'contrib' / 'qubit_resonant_liquids_20261116'))
import leading as LD  # noqa: E402


def legdata(L, q, Nmax=None):
    m = LD.parameters(q)['m']
    if Nmax is None:
        sts = LD.basis(L, q)
    else:
        sts = np.concatenate([LD.basis(L, q, n) for n in range(min(Nmax, L // m) + 1)])
    states, H = LD.matrix(L, q, states=sts, shift=True)
    return [int(s) for s in states], H.real.tocsr()


def _cont(s, L, m):
    c = [0] * m
    j = 0
    while s:
        if s & 1:
            c[j % m] += 1
        s >>= 1; j += 1
    return tuple(c)


def _rot(s, L, k):
    """cyclic shift: bit j -> bit j+k."""
    k %= L
    mask = (1 << L) - 1
    return ((s << k) | (s >> (L - k))) & mask


def build(L, q, content, pars, legs=None):
    m = LD.parameters(q)['m']
    tau = pars.get('tau', 0.0); W = pars.get('W', 0.0); Vp = pars.get('Vp', 0.0); Vm = pars.get('Vm', 0.0)
    X = pars.get('X', 0.0); mu = pars.get('mu', 0.0); lam = pars.get('lam', 0.0)
    st, Hl = legs if legs is not None else legdata(L, q, sum(content))
    idx = {s: i for i, s in enumerate(st)}
    byc = defaultdict(list)
    for a in st:
        byc[_cont(a, L, m)].append(a)
    B = []
    for ca, la in byc.items():
        cb = tuple(x - y for x, y in zip(content, ca))
        if min(cb) < 0 or cb not in byc:
            continue
        B += [(a, b) for a in la for b in byc[cb]]
    pos = {p: i for i, p in enumerate(B)}
    rows, cols, vals = [], [], []
    ip, ind, dat = Hl.indptr, Hl.indices, Hl.data
    for c, (a, b) in enumerate(B):
        ia, ib = idx[a], idx[b]
        for k in range(ip[ia], ip[ia + 1]):
            r = pos.get((st[ind[k]], b))
            if r is not None:
                rows.append(r); cols.append(c); vals.append(dat[k])
        for k in range(ip[ib], ip[ib + 1]):
            r = pos.get((a, st[ind[k]]))
            if r is not None:
                rows.append(r); cols.append(c); vals.append(dat[k])
        N = bin(a).count('1') + bin(b).count('1')
        d = -mu * N + W * bin(a & b).count('1')
        d += Vp * bin(a & _rot(b, L, -1)).count('1')      # A at x, B at x+1
        d += Vm * bin(b & _rot(a, L, -1)).count('1')      # B at x, A at x+1
        if lam:
            d += lam * (LD.dr(a, L, m) + LD.dr(b, L, m))
        rows.append(c); cols.append(c); vals.append(d)
        if tau:
            for j in range(L):
                if (a >> j & 1) and not (b >> j & 1):
                    r = pos.get((a ^ (1 << j), b | (1 << j)))
                    if r is not None:
                        rows += [r, c]; cols += [c, r]; vals += [tau, tau]
        if X:
            for j in range(L):
                k = (j + 1) % L
                # A(j)B(k), B(j),A(k) empty  ->  B(j)A(k)
                if (a >> j & 1) and (b >> k & 1) and not (b >> j & 1) and not (a >> k & 1):
                    r = pos.get((a ^ (1 << j) ^ (1 << k), b ^ (1 << j) ^ (1 << k)))
                    if r is not None:
                        rows += [r, c]; cols += [c, r]; vals += [X, X]
    H = sparse.coo_matrix((vals, (rows, cols)), shape=(len(B), len(B))).tocsr()
    return B, H


def lowest(H, k=1):
    n = H.shape[0]
    if n == 0:
        return np.array([np.inf])
    if n <= 600:
        return np.linalg.eigvalsh(H.toarray())[:k]
    return np.sort(eigsh(H, k=k, which='SA', tol=1e-10)[0])


def compositions(N, m):
    import itertools
    for c in itertools.product(range(N + 1), repeat=m):
        if sum(c) == N:
            yield c


def cyclic_reps(N, m):
    seen = set()
    for c in compositions(N, m):
        cyc = min(tuple(c[i:] + c[:i]) for i in range(m))
        if cyc not in seen:
            seen.add(cyc)
            yield cyc
