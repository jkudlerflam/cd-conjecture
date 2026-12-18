"""All orders at the two exact centers. Run with python-flint 0.9."""
from pathlib import Path
import sys
from flint import fmpq as Q, nmod as N, nmod_mat as Mat, nmod_poly as Poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'd7_majorana_20261218'))
from finite import exact


def prime(p):
    return p > 1 and all(p % i for i in range(2, int(p**0.5)+1))


def reduced(T, u, p):
    """Return the determinant in x=z+z^(-1), with no monic normalization."""
    assert prime(p)
    n = T.nrows()
    # Each rational entry must have a denominator prime to p.
    def reduce_scalar(t):
        assert t.q % p != 0
        return N(int(t.p % p), p)/N(int(t.q % p), p)

    A = Mat([[reduce_scalar(t) for t in row] for row in T.tolist()], p)
    B = Mat([[int(k == i+1)-int(i == k+1) for k in range(n)]
             for i in range(n)], p)*reduce_scalar(u)
    z, x = [], []
    for j in range(1, p):
        v = N(j, p)
        if v+1/v not in x:
            z.append(v)
            x.append(v+1/v)
        if len(z) == n+1:
            break
    assert len(x) == n+1
    det = Mat(n+1, 1, [(A*v-A.transpose()*(1/v)+B).det() for v in z], p)
    coeff = Mat([[v**k for k in range(n+1)] for v in x], p).solve(det)
    f = Poly(coeff.entries(), p)
    assert f[n] == A.det()
    return f


def irreducible(f, p):
    """Every reducible degree n polynomial has a factor of degree <= n//2."""
    x = Poly([0, 1], p)
    a = x
    for k in range(1, 1+f.degree()//2):
        a = a.pow_mod(p, f)
        assert (a-x).gcd(f).is_one()


def verify(n, w, R, rho, xi, u, p, q):
    T, F, nu, margin, loss, scale = exact(n, w, R, rho, xi)
    assert margin > 2*loss
    f, g = reduced(T, u, p), reduced(T, u, q)
    assert f.degree() == n and g.degree() == n-1
    irreducible(f, p)
    print(f'n = {n}, irreducible mod {p}, degree {n-1} mod {q}')
    print(f'  mod {p} ascending:', list(map(int, f.coeffs())))
    print(f'  mod {q} ascending:', list(map(int, g.coeffs())))


if __name__ == '__main__':
    verify(14, Q(1, 2), Q(2**22), Q(1, 8), Q(1, 128), Q(1, 2**180), 277, 607)
    verify(16, Q(1, 4), Q(2**23), Q(1, 10), Q(1, 128), Q(1, 2**229), 281, 53)
