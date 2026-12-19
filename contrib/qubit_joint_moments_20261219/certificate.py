"""Exact integer verification for odd moment completions. Standard library."""
import json
from pathlib import Path

SCALE = 10**12
DEN = 10**5
HERE = Path(__file__).resolve().parent


def positive(A):
    """Positive definite by fraction-free elimination without pivoting."""
    n = len(A)
    assert n and all(len(row) == n for row in A)
    assert all(type(x) is int for row in A for x in row)
    if any(A[i][j] != A[j][i] for i in range(n) for j in range(i)):
        return False
    B = [list(row) for row in A]
    prev = 1
    for i in range(n):
        pivot = B[i][i]
        if pivot <= 0:
            return False
        for j in range(i+1, n):
            for k in range(i+1, n):
                v = pivot*B[j][k]-B[j][i]*B[i][k]
                assert v % prev == 0
                B[j][k] = v//prev
        prev = pivot
    return True


def combine(A, B, u=1, v=1):
    n = len(A)
    return [[u*A[i][j]+v*B[i][j] for j in range(n)] for i in range(n)]


def block(A, i, n):
    return [row[i:i+n] for row in A[i:i+n]]


def dot(A, B):
    return sum(x*y for a, b in zip(A, B) for x, y in zip(a, b))


def coeff(r, Z, W):
    return [[[sum(A[r*a+i][r*b+j] for shift, A in enumerate((Z, W))
                  for a in range(3) for b in range(3) if a+b+shift == k)
              for j in range(r)] for i in range(r)] for k in range(6)]


def upper(r, M, X, hi):
    assert type(hi) is int and 0 <= hi < DEN
    assert len(X) == 6 and all(len(B) == r and all(len(row) == r for row in B) for B in X)
    for shift in (0, 1):
        H = [[X[i//r+j//r+shift][i % r][j % r] for j in range(3*r)] for i in range(3*r)]
        assert positive(H)
    for k, i, T in M:
        Y = block(X[k], i, len(T))
        assert positive(combine(Y, T, DEN, hi-DEN))
        assert positive(combine(T, Y, DEN+hi, -DEN))


def lower(r, M, Z, W, L):
    assert len(Z) == len(W) == 3*r and positive(Z) and positive(W)
    T = coeff(r, Z, W)
    assert len(L) == len(M)
    num, den = 0, 0
    for (k, i, B), left in zip(M, L):
        assert len(B) == len(left) and positive(B) and positive(left)
        s = block(T[k], i, len(B))
        right = combine(s, left)
        assert positive(right)
        num -= dot(s, B)
        den += dot(combine(left, right), B)
        for a in range(len(B)):
            for b in range(len(B)):
                T[k][a+i][b+i] = 0
    assert all(x == 0 for S in T for row in S for x in row)
    assert den > 0
    return max(0, (DEN*num)//den)


def verify(entry):
    label, r, M, X, hi, Z, W, L = entry
    assert label[-1] in ("positive", "negative", "joint")
    assert r == (4 if label[-1] == "joint" else 2)
    slots = [(k, i, 2) for i in range(0, r, 2) for k in (0, 1)]
    slots.extend((k, 0, r) for k in (3, 4, 5))
    assert [(k, i, len(B)) for k, i, B in M] == slots
    upper(r, M, X, hi)
    lo = lower(r, M, Z, W, L)
    assert lo <= hi and hi-lo <= 100
    return lo, hi


if __name__ == "__main__":
    print("L mode strip geometry | lower upper")
    for entry in json.loads((HERE/"certs.json").read_text()):
        a, b = verify(entry)
        print(*entry[0], "%.5f %.5f" % (a/DEN, b/DEN))
