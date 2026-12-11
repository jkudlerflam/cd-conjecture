"""Split H4 monomials into left-cell-only, right-cell-only and cross-junction parts and print
the one-cell operators as 2^n x 2^n matrices (units |T00|). usage: python3 cellblocks.py MODELFILE"""
import json, sys
from itertools import product
import numpy as np

def op_matrix(terms, m, modes):
    """dense matrix of sum coef*monomial restricted to `modes` (list of mode indices, JW order kept)"""
    k = len(modes)
    pos = {p: i for i, p in enumerate(modes)}
    Hm = np.zeros((2**k, 2**k))
    for S, Sp, c in terms:
        for st in range(2**k):
            occ = [(st >> (k-1-i)) & 1 for i in range(k)]
            sign, ok = 1, True
            o = occ[:]
            for p in Sp:
                i = pos[p]
                if not o[i]: ok = False; break
                sign *= (-1)**sum(o[:i]); o[i] = 0
            if not ok: continue
            for p in S[::-1]:
                i = pos[p]
                if o[i]: ok = False; break
                sign *= (-1)**sum(o[:i]); o[i] = 1
            if not ok: continue
            d = int("".join(map(str, o)), 2) if k else 0
            Hm[d, st] += sign*c
    return Hm

if __name__ == "__main__":
    d = json.load(open(sys.argv[1]))
    n = d["n"]
    terms = [t for t in d["H4_normal_ordered_over_absT00"] if t[0]]
    L = [t for t in terms if all(p < n for p in t[0]+t[1])]
    R = [t for t in terms if all(p >= n for p in t[0]+t[1])]
    X = [t for t in terms if t not in L and t not in R]
    np.set_printoptions(linewidth=200, precision=4)
    for name, part, modes in (("left-cell", L, list(range(n))), ("right-cell", R, list(range(n, 2*n)))):
        Hm = op_matrix(part, 2*n, modes)
        print(f"{name} operator ({len(part)} monomials); basis bits b0..b{n-1}; diag:")
        for st in range(2**n):
            print("   ", format(st, f"0{n}b"), f"{Hm[st,st]: .6e}")
        off = Hm - np.diag(np.diag(Hm))
        print("    max offdiag", np.abs(off).max(), " eigenvalues:", np.linalg.eigvalsh(Hm))
    print(f"cross-junction monomials: {len(X)}, max |coef| = {max(abs(t[2]) for t in X):.4e}")
    for t in sorted(X, key=lambda t: -abs(t[2]))[:10]:
        print("   ", t[0], t[1], f"{t[2]: .6e}")
