"""[exact->float] Extract the full n=2 two-cell logical model (t^12 quadratic + t^14 pair return H4).

Reuses contrib/d8_microscopic_matching_20261207/coefficient_check.py verbatim (exact rationals),
and additionally keeps the complete 16x16 order-g^4 junction matrix H4 (not only its connected
diagonal). Decomposes H4 into normal-ordered fermion operators in the JW convention of that script
(modes L0,L1,R0,R1; matrix[dest,col] with sign (-1)^{#occupied between}).
Output: model_n2.json (floats, units of |T00|, i.e. band units; physical energy = t^12*|T00|*(...)).
"""
import json, sys, time
from pathlib import Path
from itertools import product, combinations
import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "d8_microscopic_matching_20261207"
sys.path.insert(0, str(SRC))
import coefficient_check as cc
from flint import fmpq

def qf(q):
    # robust rational -> float for huge numerators/denominators
    from fractions import Fraction
    return float(Fraction(int(q.numerator), int(q.denominator)))

def jw_ops(nm):
    """Integer JW annihilators on 2^nm Fock space; basis index = bits b0..b_{nm-1} lexicographic (b0 most significant)."""
    dim = 2 ** nm
    ops = []
    for p in range(nm):
        m = np.zeros((dim, dim), dtype=np.int64)
        for col in range(dim):
            bits = [(col >> (nm - 1 - q)) & 1 for q in range(nm)]
            if bits[p]:
                sign = (-1) ** sum(bits[:p])
                nb = bits.copy(); nb[p] = 0
                row = int("".join(map(str, nb)), 2)
                m[row, col] = sign
        ops.append(m)
    return ops


def normal_ordered_basis(nm=4):
    """All number-conserving normal-ordered monomials c^dag_{S[0]}..c^dag_{S[-1]} c_{Sp[-1]}..c_{Sp[0]}."""
    c = jw_ops(nm)
    cd = [m.T.copy() for m in c]
    basis = {}
    for k in range(nm + 1):
        for S in combinations(range(nm), k):
            for Sp in combinations(range(nm), k):
                op = np.eye(2 ** nm, dtype=np.int64)
                for s_ in S:
                    op = op @ cd[s_]
                for s_ in reversed(Sp):
                    op = op @ c[s_]
                basis[S, Sp] = op
    return basis


def decompose(h4, D):
    """Exact rational decomposition of the 16x16 H4 into normal-ordered monomials."""
    from flint import fmpq_mat
    nm = 4
    # check the JW convention of cc.BITS matches ours (b0 most significant)
    assert [int("".join(map(str, b)), 2) for b in cc.BITS] == list(range(D))
    basis = normal_ordered_basis(nm)
    keys = list(basis)
    nconv = lambda i: bin(i).count("1")
    entries = [(i, j) for i in range(D) for j in range(D) if nconv(i) == nconv(j)]
    assert len(entries) == len(keys) == 70
    for i in range(D):
        for j in range(D):
            if nconv(i) != nconv(j):
                assert h4[i, j] == 0, "H4 does not conserve payload number"
    A = fmpq_mat(70, 70)
    b = fmpq_mat(70, 1)
    for r, (i, j) in enumerate(entries):
        b[r, 0] = h4[i, j]
        for cidx, key in enumerate(keys):
            v = int(basis[key][i, j])
            if v:
                A[r, cidx] = v
    sol = A.solve(b)
    return {key: sol[k, 0] for k, key in enumerate(keys)}


def main():
    t0 = time.time()
    words = cc.PhysicalWords()
    s = cc.sources()
    x = words.apply_inverse(s)
    y = words.convert(x)
    z = words.apply_inverse(y)
    h2 = -cc.gram(y, z)
    t, scalar0, scalar2 = cc.tree_prediction()
    assert h2 == scalar2 * cc.ident(cc.DIM) + cc.quadratic_transfer(t)
    zz = words.convert(z)
    h4 = -cc.gram(zz, words.apply_inverse(zz))
    # reproduce the archived connected diagonal as a guard
    idx = [cc.BITS.index(tuple(map(int, b))) for b in ("1010", "1000", "0010", "0000")]
    conn = h4[idx[0], idx[0]] - h4[idx[1], idx[1]] - h4[idx[2], idx[2]] + h4[idx[3], idx[3]]
    ref = json.loads((SRC / "coefficient_check.json").read_text())["g4_connected_diagonal"]["value"]
    assert str(conn) == ref, "connected diagonal does not reproduce archived value"
    D = cc.DIM
    coeffs = decompose(h4, D)
    H4 = np.array([[qf(h4[i, j]) for j in range(D)] for i in range(D)])
    T = np.array([[qf(t[i, j]) for j in range(cc.N)] for i in range(cc.N)])
    scale = abs(T[0, 0])
    out = {
        "status": "[exact->float] reproduced from coefficient_check.py; H4 is the full order lambda^2 g^4 = t^14 two-cell junction",
        "n": cc.N, "bits": "left_0 left_1 right_0 right_1 (JW order)",
        "abs_T00_physical_units_of_t12": scale,
        "T_over_absT00": (T / scale).tolist(),
        "u_over_absT00": float(cc.U_RATIO), "chi_over_u": float(cc.BETA),
        "scalar_g0": qf(scalar0), "scalar_g2_over_absT00": qf(scalar2) / scale,
        "H4_over_absT00": (H4 / scale).tolist(),
        "H4_symmetric_maxdev": float(np.abs(H4 - H4.T).max() / scale),
        "H4_normal_ordered_over_absT00": [[list(S), list(Sp), qf(c) / scale] for (S, Sp), c in coeffs.items() if c != 0],
        "connected_diag_over_absT00": qf(conn) / scale,
        "runtime_s": time.time() - t0,
    }
    (HERE / "model_n2.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "H4_over_absT00"}, indent=1))

if __name__ == "__main__":
    main()
