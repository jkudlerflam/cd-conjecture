"""Decompose the exact n=2 order-g^4 two-cell junction (COEFFICIENT.md) into fermion monomials.

Reuses contrib/d8_microscopic_matching_20261207/coefficient_check.py (exact rationals).
Modes ordered (L0, L1, R0, R1) with the Jordan-Wigner convention of quadratic_transfer.
Output: h4_n2.json with T (g^2 hopping), and the g^4 junction decomposed into
scalar, one-body c_a^dag c_b, and two-body c_a^dag c_b^dag c_d c_c coefficients (floats, |T00| units).
"""
import json, sys
from itertools import product, combinations
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d8_microscopic_matching_20261207"))
import coefficient_check as cc

words = cc.PhysicalWords()
s = cc.sources()
x = words.apply_inverse(s); y = words.convert(x); z = words.apply_inverse(y)
zz = words.convert(z)
h4 = -cc.gram(zz, words.apply_inverse(zz))
t, s0, s2 = cc.tree_prediction()
scale = abs(t[0, 0])
H4 = np.array([[float(h4[i, j] / scale) for j in range(16)] for i in range(16)])
T = np.array([[float(t[i, j] / scale) for j in range(2)] for i in range(2)])
# Jordan-Wigner annihilators on 4 modes, basis = cc.BITS (bit tuple, mode 0 first)
BITS = cc.BITS
def ann(m):
    A = np.zeros((16, 16))
    for col, b in enumerate(BITS):
        if b[m]:
            d = list(b); d[m] = 0
            A[BITS.index(tuple(d)), col] = (-1) ** sum(b[:m])
    return A
c = [ann(m) for m in range(4)]
cd = [a.T for a in c]
# check JW convention against quadratic_transfer
Q = cc.quadratic_transfer(t)
Qf = np.array([[float(Q[i, j] / scale) for j in range(16)] for i in range(16)])
Hop = sum(T[i, j] * (cd[i] @ c[2 + j] + cd[2 + j] @ c[i]) for i in range(2) for j in range(2))
sgn = np.sign(np.sum(Qf * Hop))
assert np.allclose(Qf, sgn * Hop, atol=1e-12), "JW convention mismatch"
basis, labels = [np.eye(16)], ["1"]
for a, b in product(range(4), repeat=2):
    basis.append(cd[a] @ c[b]); labels.append(f"cd{a} c{b}")
pairs = list(combinations(range(4), 2))
for (a, b), (cc_, dd) in product(pairs, repeat=2):
    basis.append(cd[a] @ cd[b] @ c[dd] @ c[cc_]); labels.append(f"cd{a} cd{b} c{dd} c{cc_}")
for trip in combinations(range(4), 3):
    for trip2 in combinations(range(4), 3):
        a, b, e = trip; p, q, r = trip2
        basis.append(cd[a] @ cd[b] @ cd[e] @ c[r] @ c[q] @ c[p]); labels.append(f"cd{a}cd{b}cd{e} c{r}c{q}c{p}")
basis.append(cd[0] @ cd[1] @ cd[2] @ cd[3] @ c[3] @ c[2] @ c[1] @ c[0]); labels.append("n0n1n2n3")
B = np.array([m.ravel() for m in basis]).T
# exact rational solve of the normal equations (B has entries 0, +-1)
from flint import fmpq_mat
Bq = fmpq_mat(B.shape[0], B.shape[1], [int(v) for v in B.ravel()])
hq = fmpq_mat(256, 1, [h4[i, j] / scale for i in range(16) for j in range(16)])
cq = (Bq.transpose() * Bq).solve(Bq.transpose() * hq)
assert Bq * cq == hq, "h4 not in the number-conserving monomial span"
coef = np.array([float(cq[i, 0]) for i in range(B.shape[1])])
out = {"note": "n=2, a=4, D=64, w=1/2, termination 1 member of COEFFICIENT.md; units |T00| (lambda^2 g^2 for T, lambda^2 g^4 for h4)",
       "abs_T00": float(scale), "sign_JW_vs_quadratic_transfer": float(sgn), "T_over_absT00": T.tolist(),
       "h4_terms": {l: float(v) for l, v in zip(labels, coef) if abs(v) > 1e-12 * np.abs(coef).max()}}
print(json.dumps(out, indent=1))
Path(HERE / "h4_n2.json").write_text(json.dumps(out, indent=1) + "\n")
