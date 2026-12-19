"""Momentum certificates for the one-pair five-letter variant."""

from flint import nmod as F, nmod_mat as Mat, nmod_poly as Poly
from math import isqrt


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p)+1))


def profiles(n, t, near, p):
    x = Poly([0, 1], p)

    def signed(far):
        a = x+4+far
        prev, D = Poly([1], p), a*a
        A, B = 1+t*t, 1-t*t
        v = []
        for j in range(n):
            z = x+4+(near if j == n-1 else 0)
            v.append((-2*t*B**(n-1-j))*a)
            a, prev, D = (z*D-A*a, D, z*z*D-2*A*z*a+B*B*prev)
        return D, v

    D, V = signed(2*t)
    E, W = signed(0)
    return D*E, [a*E-b*D for a, b in zip(V, W)]


def matrices(n, r, p):
    """Physical link after staggering and the internal skew term, mod p."""
    assert prime(p) and p > 2 and 0 < r < p
    t, x = F(r, p), Poly([0, 1], p)
    Q, V = profiles(n, t, 2*t, p)
    S, W = profiles(n, t, 0, p)
    W.reverse()
    den = 4*(1+6*t*t+t**4)
    gcd, inv, _ = S(-x).xgcd(Q)
    if not den or not gcd.is_one():
        return None
    d = 4*(n+1)
    assert Q.degree() == S.degree() == d
    assert Q[d] == S[d] == 1
    assert (inv*S(-x)) % Q == 1
    seq = []
    for _ in range(2*d-1):
        seq.append(inv[d-1])
        inv = (x*inv) % Q
    L = Mat([[v[i] for i in range(d)] for v in V], p)
    R = Mat([[(-1)**i*w[i] for i in range(d)] for w in W], p)
    H = Mat([seq[i:i+d] for i in range(d)], p)
    T = L*H*R.transpose()*((1-t*t)**2/den)
    J = Mat([[int(j == i+1)-int(i == j+1) for j in range(n)]
             for i in range(n)], p)
    return T, J*(t**8)


def determinant(A, B, p):
    n = A.nrows()
    assert n % 2 == 0 and p > 2*n
    values = {}
    AT = A.transpose()
    for j in range(1, p):
        z = F(j, p)
        u = int(z+1/z)
        if u not in values:
            values[u] = (A*z-AT*(1/z)+B).det()
        if len(values) == n+1:
            break
    V = Mat([[pow(u, j, p) for j in range(n+1)] for u in values], p)
    f = Poly(V.solve(Mat(n+1, 1, list(values.values()), p)).entries(), p)
    assert f[n] == A.det()
    return f


def irreducible(f, p):
    x = Poly([0, 1], p)
    a = x
    for _ in range(f.degree()//2):
        a = a.pow_mod(p, f)
        if not (a-x).gcd(f).is_one():
            return False
    return True


def classify(n, p, r, need_drop):
    AB = matrices(n, r, p)
    if AB is None or bool(AB[0].det()) == need_drop:
        return False
    f = determinant(*AB, p)
    if need_drop:
        return f.degree() == n-1
    return f.degree() == n and irreducible(f, p)

def verify(n, p, a, q, b):
    assert n >= 2 and n % 2 == 0
    assert p != q and min(p, q) > 2*n
    assert classify(n, p, a, False)
    assert classify(n, q, b, True)
    # t=1/m with m the first admissible denominator in both classes.
    base = 1 << (11*n+20)
    assert base*base > 5*10**(6*(n+1))
    delta = (pow(a, -1, p)-base) % p
    delta += p*((pow(b, -1, q)-base-delta)*pow(p, -1, q) % q)
    m = base+delta
    assert 0 <= delta < p*q and m*a % p == m*b % q == 1
    if n <= 6:
        # Compare after the rational pair integration, including its scale.
        from transfer import transfer
        T, factor, _ = transfer(n, 1, m)
        for prime_, r in ((p, a), (q, b)):
            actual, _ = matrices(n, r, prime_)
            for i in range(n):
                for j in range(n):
                    x = T[i, j]*factor
                    assert x.q % prime_
                    assert actual[i, j]*int(x.q % prime_) == F(int(x.p % prime_), prime_)
    print(n, 11*n+20, delta, p, a, q, b)


if __name__ == '__main__':
    print('n exponent increment p t_mod_p q t_mod_q')
    for case in (
        (2, 17, 7, 19, 6),
        (4, 17, 2, 19, 16),
        (6, 17, 9, 23, 10),
        (8, 19, 14, 31, 23),
        (10, 23, 9, 37, 9),
        (12, 29, 6, 41, 23),
        (14, 29, 18, 41, 26),
        (16, 37, 22, 41, 30),
        (18, 37, 31, 43, 8),
        (20, 41, 12, 47, 28),
        (22, 47, 4, 59, 31),
        (24, 53, 13, 61, 13),
        (26, 53, 15, 59, 12),
        (28, 67, 47, 59, 49),
        (30, 61, 13, 67, 3),
        (32, 67, 6, 71, 7),
        (36, 79, 32, 73, 9),
        (40, 83, 59, 89, 42),
        (48, 97, 42, 107, 22),
        (50, 101, 9, 103, 19),
        (64, 131, 27, 137, 63),
        (80, 163, 78, 167, 15),
        (100, 211, 202, 229, 216),
        (128, 257, 36, 263, 61),
        (200, 401, 384, 409, 143),
    ):
        verify(*case)
