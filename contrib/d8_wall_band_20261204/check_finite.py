"""Certify finite-rail crossing counts using rational inverses and Sturm's theorem."""
from itertools import product

import sympy as sy
from flint import fmpq, fmpq_mat


def transfer(n, D, mass=4, walk=fmpq(1, 2)):
    m = n + 2
    N = 2*m
    h = fmpq_mat(N, N)
    for j in range(N):
        h[j, j] = mass + (D if j >= m else 0)
    for start, hop in ((0, walk), (m, 1)):
        for j in range(start, start + m - 1):
            h[j, j+1] = h[j+1, j] = -hop
    h[0, m] = h[m, 0] = -1
    pair = fmpq_mat(N*N, N*N)
    for i, j, k in product(range(N), repeat=3):
        pair[i*N+j, k*N+j] += h[i, k]
        pair[i*N+j, i*N+k] += h[j, k]
    source = fmpq_mat(N*N, 1)
    source[(N-1)*N, 0] = 1
    x = pair.solve(source)
    left, right = fmpq_mat(N*N, n), fmpq_mat(N*N, n)
    for bit, other in product(range(n), range(N)):
        l, r = (bit+1)*N + other, other*N + bit
        left[l, bit], right[r, bit] = x[l, 0], x[r, 0]
    return -2 * left.transpose() * pair.solve(right)


def syq(val):
    return sy.Rational(int(val.numerator), int(val.denominator))


def unit_circle_count(T, level):
    """Interpolate the real degree-n polynomial in x=z+1/z, then isolate."""
    n = T.nrows()
    unit = fmpq_mat(n, n)
    for i in range(n):
        unit[i, i] = 1
    x = sy.Symbol("x")
    samples = []
    for z in range(1, n+2):
        inv = fmpq(1, z)
        H = z*T + inv*T.transpose() - level*unit
        samples.append((syq(z + inv), syq(H.det())))
    poly = sy.Poly(sy.interpolate(samples, x), x)
    assert poly.degree() == n and poly.eval(2) and poly.eval(-2)
    assert sy.gcd(poly, poly.diff()).degree() == 0
    return 2 * int(poly.count_roots(-2, 2))


if __name__ == "__main__":
    for n, expected in ((2, 4), (3, 6), (4, 4), (5, 6), (6, 8), (10, 12)):
        D = 4096
        T = transfer(n, D, walk=fmpq(1, 8))
        field = fmpq(1, D**(2*(n+2)) * 10**(7*n+6))
        count = unit_circle_count(T, field)
        print(f"n={n}   D={D}   simple Fermi points={count}")
        assert count == expected
