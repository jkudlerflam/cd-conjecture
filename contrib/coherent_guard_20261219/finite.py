"""Integer-only certificate for two finite neighboring-pair boundary selectors."""

STATE = (0, 3, 1, 2, 1, 0, 0, -1, 3, 0, 0, -1, -2, 1, 1, -4)
COEFF = (
    (-3, 4, 4, 2, 5, -11, -4, 8, -10, -2, -10, 2, 12, 4, -3, -12, -2,
     -12, -10, -14, -13, -9, -10),
    (-10, 14, 10, 6, 19, -34, -12, 23, -30, -10, -27, 6, 36, 10, -6, -36, -6,
     -38, -28, -38, -39, -30, -28),
)
WORDS = ["I"*i + p + "I"*(4-len(p)-i)
         for p in ["X", "Z", "XX", "XZ", "ZX", "ZZ", "YY"] for i in range(5-len(p))]


def column(p, j):
    """Image row and coefficient of i^(-number of Y) times the Pauli word."""
    a = 1
    for k, letter in enumerate(p):
        b = 8 >> k
        if letter in "ZY" and j & b:
            a = -a
        if letter in "XY":
            j ^= b
    return j, a


def apply(p):
    r = [0]*16
    for j, c in enumerate(STATE):
        i, s = column(p, j)
        r[i] = s*c
    return r


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rank(m):
    # Rectangular integer row elimination, no divisions required.
    m = [list(row) for row in m]
    n = 0
    for i in range(len(m[0])):
        j = next((j for j in range(n, len(m)) if m[j][i]), None)
        if j is None:
            continue
        m[n], m[j] = m[j], m[n]
        for j in range(n+1, len(m)):
            a, b = m[n][i], m[j][i]
            if b:
                m[j] = [a*x - b*y for x, y in zip(m[j], m[n], strict=True)]
        n += 1
    return n


def minors(a):
    # Symmetric fraction-free elimination. Diagonal pivots are leading minors.
    m = [row[:] for row in a]
    d = 1
    for k in range(16):
        p = m[k][k]
        assert p > 0
        yield p
        for i in range(k+1, 16):
            for j in range(k+1, 16):
                x = p*m[i][j] - m[i][k]*m[k][j]
                assert x % d == 0
                m[i][j] = x//d
        d = p


def check(c, minus_energy, gap_den, gap_num):
    h = [[0]*16 for _ in STATE]
    for p, b in zip(WORDS, c, strict=True):
        for j in range(16):
            i, s = column(p, j)
            h[i][j] += (-1 if p.count("Y") == 2 else 1)*b*s
    assert h == list(map(list, zip(*h)))
    assert all(dot(row, STATE) == -minus_energy*x
               for row, x in zip(h, STATE, strict=True))
    m = [[gap_den*(z + minus_energy*(i == j)) - gap_num*(i == j)
          + STATE[i]*STATE[j] for j, z in enumerate(row)] for i, row in enumerate(h)]
    pivots = list(minors(m))
    print("ground", -minus_energy, "strict gap bound", f"{gap_num}/{gap_den}",
          "positive minors", len(pivots), "det", pivots[-1])


if __name__ == "__main__":
    assert dot(STATE, STATE) == 48
    for p in ("ZZII", "IIZZ"):
        assert dot(STATE, apply(p)) == 24
    words = {"ZZZZ"}
    for p in ("XI", "ZX", "YZ", "IY"):
        words.update((p+"II", "II"+p))
    for a in ("XI", "ZX"):
        for b in ("YZ", "IY"):
            words.update((a+b, "ZZ"+a, b+"ZZ"))
    for p in words:
        assert dot(STATE, apply(p)) == 0, p
    print(len(words), "zero means, individual parities both 1/2")
    dim = len(WORDS)+1 - rank([list(STATE)]+[apply(p) for p in WORDS])
    print("dimension of the real eigenvector-preserving space modulo constants", dim)
    assert dim == 8
    check(COEFF[0], 42, 12, 1)
    check(COEFF[1], 124, 10, 9)
