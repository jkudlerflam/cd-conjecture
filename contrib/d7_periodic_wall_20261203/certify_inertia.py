"""Certified inertia of sym(T_1) at leading order (balanced: no spectral flow at small background).

From certificates/blocks_leading_n{n}.json: S_c = (T_c + T_c^T)/2 exact rationals, entry radii
r_ij.  The inertia of S_c - d and S_c + d (exact LDL^T pivots, symmetric pivoting not needed
when no pivot vanishes; a zero pivot aborts) agree, so S_c has no eigenvalue in [-d, d];
with d > ||radius||_F every matrix of the enclosure box has the same inertia.
Also reports the exact cofactor (left null) vector norm  |l| = sigma_1 ... sigma_{n-1}
(product of the nonzero singular values of T, which enters c_{n-1} = l^T M e_{n-1}).
Usage: python3 certify_inertia.py n ...
"""
import json, os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "small_d_unbounded_20261130"))
from exact_band import ldl_pivots


def inertia(A):
    p = ldl_pivots(A)
    assert all(x != 0 for x in p) and len(p) == len(A)
    return sum(1 for x in p if x < 0), sum(1 for x in p if x > 0)


def det(A):
    n = len(A); A = [r[:] for r in A]; d = F(1)
    for j in range(n):
        piv = next((i for i in range(j, n) if A[i][j] != 0), None)
        if piv is None:
            return F(0)
        if piv != j:
            A[j], A[piv] = A[piv], A[j]; d = -d
        d *= A[j][j]
        for i in range(j + 1, n):
            f = A[i][j] / A[j][j]
            for k in range(j, n):
                A[i][k] -= f * A[j][k]
    return d


for a in sys.argv[1:]:
    n = int(a)
    b = json.load(open(os.path.join(HERE, "certificates", "blocks_leading_n%d.json" % n)))
    T = [[F(x) for x in row] for row in b["T_centre"]]
    u = max(abs(x) for row in T for x in row)
    T = [[x / u for x in row] for row in T]
    rad = [[F(x) / u for x in row] for row in b["T_radius"]]
    S = [[(T[i][j] + T[j][i]) / 2 for j in range(n)] for i in range(n)]
    rF2 = sum(r * r for row in rad for r in row)
    d = F(1, 10 ** 30)
    assert d * d > 4 * rF2
    i0 = inertia(S)
    im = inertia([[S[i][j] - (d if i == j else 0) for j in range(n)] for i in range(n)])
    ip = inertia([[S[i][j] + (d if i == j else 0) for j in range(n)] for i in range(n)])
    ok = i0 == im == ip
    # cofactor vector of the zero last column: l_i = (-1)^{i+n-1} det T[rows != i, cols != n-1]
    l = []
    for i in range(n):
        sub = [[T[r][c] for c in range(n - 1)] for r in range(n) if r != i]
        l.append((-1) ** (i + n - 1) * det(sub))
    l2 = sum(x * x for x in l)
    out = dict(n=n, unit="u = max|T_c|", sym_T_inertia_neg_pos=list(i0), inertia_certified=ok,
               no_eigenvalue_within=float(d), product_singular_values_sq=float(l2),
               product_singular_values=float(l2) ** 0.5,
               left_null_vector_normalised=[float(x) / float(l2) ** 0.5 for x in l])
    print(out)
    json.dump(out, open(os.path.join(HERE, "certificates", "inertia_leading_n%d.json" % n), "w"), indent=1)
