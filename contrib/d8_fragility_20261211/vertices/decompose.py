"""[exact] Normal-ordered fermion decomposition of a number-conserving 2^m x 2^m matrix.

Convention (identical to contrib/d8_rg_matching_20261211/numerics/extract_model.py):
basis index = bits b_0..b_{m-1}, b_0 most significant; c_p has JW sign (-1)^{sum_{q<p} b_q};
monomial key (S, Sp), S, Sp increasing tuples of equal length k, means
    c^dag_{S[0]} ... c^dag_{S[k-1]} c_{Sp[k-1]} ... c_{Sp[0]}.
Triangular elimination over the minimal states |Sp> -> |S>; exact over Q (python-flint fmpq).
"""
from itertools import combinations


def apply_monomial(S, Sp, state, m):
    """Return (sign, new_state) or None; state is an int with bit (m-1-p) for mode p."""
    occ = lambda st, p: (st >> (m - 1 - p)) & 1
    sign = 1
    st = state
    # operator string acting on ket: first c_{Sp[0]}, then c_{Sp[1]}, ..., then c^dag_{S[k-1]}, ..., c^dag_{S[0]}
    for p in Sp:
        if not occ(st, p):
            return None
        sign *= (-1) ** bin(st >> (m - p)).count("1")
        st ^= 1 << (m - 1 - p)
    for p in S[::-1]:
        if occ(st, p):
            return None
        sign *= (-1) ** bin(st >> (m - p)).count("1")
        st ^= 1 << (m - 1 - p)
    return sign, st


def decompose(entries, m, zero, tol=None):
    """entries: dict (row, col) -> value (number conserving). Returns dict (S,Sp)->coef (nonzero only)."""
    res = dict(entries)
    coeffs = {}
    modes = range(m)
    for k in range(m + 1):
        for S in combinations(modes, k):
            sS = sum(1 << (m - 1 - p) for p in S)
            for Sp in combinations(modes, k):
                sSp = sum(1 << (m - 1 - p) for p in Sp)
                val = res.get((sS, sSp))
                if not val or (tol is not None and abs(val) <= tol):
                    continue
                sign, dest = apply_monomial(S, Sp, sSp, m)
                assert dest == sS
                c = val * sign
                coeffs[S, Sp] = c
                free = [p for p in modes if p not in S and p not in Sp]
                for r in range(len(free) + 1):
                    for X in combinations(free, r):
                        st = sSp | sum(1 << (m - 1 - p) for p in X)
                        sg, d = apply_monomial(S, Sp, st, m)
                        key = (d, st)
                        res[key] = res.get(key, zero) - c * sg
    if tol is None:
        left = {k: v for k, v in res.items() if v}
    else:
        left = {k: v for k, v in res.items() if abs(v) > tol}
    assert not left, f"decomposition residual nonzero: {len(left)} entries"
    return coeffs
