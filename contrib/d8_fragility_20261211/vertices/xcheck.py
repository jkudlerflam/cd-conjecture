"""[numerical] Independent float64 cross-check of H4 on the literal two-cell chain.

Builds the chain  P | M bulk sites | P | M bulk sites | P  (2M+3 sites, M=n+2) and applies the literal
64x64 bond (bond.full_bond) on every one of its 2M+2 bonds, enumerating reachable words by BFS.
No use of PhysicalWords / species-data blocks / walk-gauge bookkeeping of junction.py.
  S  : -(wall)^2 through the Q state, from bond family "wall" at sqrt(lambda U)=1 (only the middle wall
       is allowed to be excited; the outer P's belong to the neighbouring junctions),
  K0 : base family + diagonal energies (lambda=g=0), V: conversion family (g=1).
Then (a) perturbative: H4 = -(V R V R S)^T R (V R V R S) by sparse LU;
     (b) finite difference: F(g) = -S^T (K0+gV)^{-1} S at several g, off-diagonal entries / g^4.
usage: python3 xcheck.py MEMBER
"""
import json, sys
from itertools import product
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_wall_band_20261204"))
from bond import LETTERS, full_bond  # noqa
from junction import MEMBERS  # noqa (controls only)

name = sys.argv[1]
p = MEMBERS[name]
n, a, D, w, term = p["n"], p["a"], p["D"], float(p["walk"]), p["termination"]
M = n + 2
L = 2 * M + 3
MID = M + 1
pairs = list(product(LETTERS, repeat=2))
base = full_bond(w, D, 0, 0, 4, a=a, termination=term)
conv = full_bond(w, D, 1, 0, 4, a=a, termination=term) - base
wallb = full_bond(w, D, 0, 1, 1, a=a, termination=term) - full_bond(w, D, 0, 0, 1, a=a, termination=term)
# wallb contains wall amplitudes and the wall energy shift 2*lam on P,Q (diag); keep off-diagonal only
wallb = wallb - np.diag(np.diag(wallb))


def local_moves(mat, word, bonds):
    out = []
    for k in bonds:
        j = pairs.index(word[k:k+2])
        for i in np.nonzero(mat[:, j])[0]:
            nw = word[:k] + pairs[i] + word[k+2:]
            out.append((nw, mat[i, j]))
    return out


def diag_energy(word):
    return sum(base[pairs.index(word[k:k+2])] [pairs.index(word[k:k+2])] for k in range(L - 1))


code = []
for bits in product("01", repeat=2 * n):
    code.append(("P", "0") + bits[:n] + ("0", "P", "0") + bits[n:] + ("0", "P"))
assert all(len(c) == L for c in code)
mid_bonds = [MID - 1, MID]
allb = list(range(L - 1))
# source: two wall moves through Q at the middle wall
S = {}
for col, c in enumerate(code):
    for q, amp1 in local_moves(wallb, c, mid_bonds):
        if q[MID] != "Q":
            continue
        for r, amp2 in local_moves(wallb, q, mid_bonds):
            if r[MID] != "P" or r in code:
                continue
            S.setdefault(r, {})
            S[r][col] = S[r].get(col, 0) - amp1 * amp2
# BFS over base+conversion moves (never touching the walls' P->Q)
index = {}
queue = list(S)
for s in queue:
    index.setdefault(s, len(index))
rows, cols, vals, vr, vc, vv = [], [], [], [], [], []
i0 = 0
while i0 < len(queue):
    wd = queue[i0]; i0 += 1
    j = index[wd]
    rows.append(j); cols.append(j); vals.append(diag_energy(wd))
    for mat, (R, C, V) in ((base, (rows, cols, vals)), (conv, (vr, vc, vv))):
        offd = mat - np.diag(np.diag(mat))
        for nw, amp in local_moves(offd, wd, allb):
            if nw not in index:
                index[nw] = len(index); queue.append(nw)
            R.append(index[nw]); C.append(j); V.append(amp)
N = len(index)
K0 = sp.csc_matrix((vals, (rows, cols)), shape=(N, N))
V = sp.csc_matrix((vv, (vr, vc)), shape=(N, N))
Smat = np.zeros((N, len(code)))
for wd, dct in S.items():
    for col, v in dct.items():
        Smat[index[wd], col] = v
print(f"{name}: pair space reached {N}, sources {len(S)}", flush=True)
lu = spl.splu(K0)
x = lu.solve(Smat); y = V @ x; z = lu.solve(y); zz = V @ z; ww = lu.solve(zz)
H4 = -zz.T @ ww
H2 = -y.T @ z
model = json.loads((HERE / f"model_{name}.json").read_text())
s = model["abs_T00_in_lambda2g2_units"]
H4m = np.array(model["H4_over_absT00"]) * s if "H4_over_absT00" in model else None
from cellblocks import op_matrix
terms = model["H4_normal_ordered_over_absT00"]
Hex = op_matrix(terms, 2 * n, list(range(2 * n))) * s
# compare: off-diagonal entries (relative), and connected diagonal combinations
off = ~np.eye(len(code), dtype=bool)
big = np.abs(Hex) > 0
rel_off = np.abs(H4 - Hex)[off & big] / np.abs(Hex)[off & big]
print("H4 off-diagonal: max rel dev", rel_off.max(), " nonzero count", (off & big).sum(),
      " max float entry where exact is zero", np.abs(H4[off & ~big]).max(initial=0))
dg = np.diag(H4) - H4[0, 0]; dge = np.diag(Hex) - Hex[0, 0]
mask = np.abs(dge) > 1e-12 * abs(Hex[0, 0])
print("H4 diagonal differences d_b - d_0 (resolvable ones): max rel dev",
      (np.abs(dg - dge)[mask] / np.abs(dge)[mask]).max(), " count", mask.sum(),
      " scalar rel dev", abs(H4[0, 0] / Hex[0, 0] - 1))
# finite difference in g for off-diagonal entries that vanish at g^0, g^2
gs = [1e-2, 5e-3, 2.5e-3]
offs = []
for g in gs:
    F = -Smat.T @ spl.splu(sp.csc_matrix(K0 + g * V)).solve(Smat)
    offs.append(F)
H2off = np.abs(H2) * off > 0
sel = off & big & ~H2off  # entries with no g^2 part
est = [(F[sel] / g**4) for F, g in zip(offs, gs)]
# Richardson for g^6 correction: est(g) = h4 + c g^2
rich = (est[1] * gs[0]**2 - est[0] * gs[1]**2) / (gs[0]**2 - gs[1]**2)
rel = np.abs(rich - Hex[sel]) / np.abs(Hex[sel])
print(f"finite difference (g={gs}) on {sel.sum()} off-diagonal g^4-only entries: max rel dev (raw g={gs[-1]})",
      np.max(np.abs(est[-1] - Hex[sel]) / np.abs(Hex[sel])), " Richardson", rel.max(), " median", np.median(rel))
if "--detail" in sys.argv:
    idx = np.argwhere(off & big)
    devs = sorted(((abs(H4[i, j] - Hex[i, j]) / abs(Hex[i, j]), abs(Hex[i, j]) / s, i, j) for i, j in idx), reverse=True)
    for d_, m_, i, j in devs[:12]:
        print(f"   rel {d_:.2e}  |exact|/|T00| {m_:.3e}  rows {format(i, f'0{2*n}b')} {format(j, f'0{2*n}b')}")
    # entries resolvable: relative to roundoff of the largest contribution in that row
    for thr in (1e-20, 1e-15, 1e-10, 1e-5, 1):
        mk = [(d_ ) for d_, m_, i, j in devs if m_ > thr]
        print(f"   entries with |exact| > {thr:g}|T00|: {len(mk)}, max rel dev {max(mk) if mk else 0:.2e}")
if "--exact" in sys.argv:
    # exact rational version of path (a): components of K0 found by graph search, each solved with fmpq
    import time
    from fractions import Fraction
    from flint import fmpq, fmpq_mat
    from scipy.sparse.csgraph import connected_components
    t0 = time.time()
    ncomp, lab = connected_components(K0, directed=False)
    members = [[] for _ in range(ncomp)]
    for i, c in enumerate(lab):
        members[c].append(i)
    K0c, Vc = K0.tocsc(), V.tocsc()
    toq = lambda f: fmpq(*Fraction(f).as_integer_ratio())

    def solve(vec):  # vec: dict row -> dict col -> fmpq ; returns K0^{-1} vec
        bycomp = {}
        for r, d in vec.items():
            bycomp.setdefault(lab[r], {})[r] = d
        out = {}
        for c, rowsd in bycomp.items():
            mem = members[c]; pos = {r: k for k, r in enumerate(mem)}
            A = fmpq_mat(len(mem), len(mem))
            sub = K0c[mem][:, mem].tocoo()
            for i, j, v in zip(sub.row, sub.col, sub.data):
                A[i, j] = toq(v)
            colset = sorted({cc for d in rowsd.values() for cc in d})
            cp = {cc: k for k, cc in enumerate(colset)}
            B = fmpq_mat(len(mem), len(colset))
            for r, d in rowsd.items():
                for cc, v in d.items():
                    B[pos[r], cp[cc]] = v
            X = A.solve(B)
            for k, r in enumerate(mem):
                d = {cc: X[k, cp[cc]] for cc in colset if X[k, cp[cc]]}
                if d:
                    out[r] = d
        return out

    def applyV(vec):
        out = {}
        Vr = V.tocsr()
        for r, d in vec.items():
            pass
        Vcoo = V.tocoo()
        cols_of = {}
        for i, j, v in zip(Vcoo.row, Vcoo.col, Vcoo.data):
            cols_of.setdefault(j, []).append((i, toq(v)))
        for r, d in vec.items():
            for i, v in cols_of.get(r, []):
                tgt = out.setdefault(i, {})
                for cc, val in d.items():
                    tgt[cc] = tgt.get(cc, fmpq(0)) + v * val
        return out

    S0 = {}
    for wd, dct in S.items():
        S0[index[wd]] = {c: toq(v) for c, v in dct.items()}
    xq = solve(S0); zzq = applyV(solve(applyV(xq))); wq = solve(zzq)
    dim = len(code)
    h4q = fmpq_mat(dim, dim)
    for r in zzq.keys() & wq.keys():
        for i, a_ in zzq[r].items():
            for j, b_ in wq[r].items():
                h4q[i, j] -= a_ * b_
    from junction import Member
    ref = Member(**p).run(check=False, log=lambda s: None)["h4"]
    print(f"[exact] independent literal-chain rational H4 == junction.py H4: {h4q == ref}  ({time.time()-t0:.0f}s, {ncomp} K0 components)")
