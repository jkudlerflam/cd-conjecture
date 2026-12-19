"""Exact checks of (26) and (32), plus a high-precision test of (27) and (31)."""
from itertools import permutations
from math import factorial
from mpmath import mp
from flint import fmpz_poly, fmpq as Q, fmpq_mat
from profiles import normalized, x, P


def determinant_check():
    y = fmpz_poly([0, 1])
    rising = [fmpz_poly([1])]
    for j in range(10):
        rising.append(rising[-1]*(y+j))
    s = (0, 3, 4, 5)
    det = 0
    for perm in permutations(s):
        term = (-1)**sum(a > b for j, a in enumerate(perm) for b in perm[j+1:])
        for a, b in zip(s, perm):
            term *= rising[a+b]
        det += term
    assert det == (240*y**3*(y+1)**3*(y+2)**3*(y+3)**2*(y+4)**2*(y+5)**2
                   *(y+6)*(5*y*y+20*y+21))


def path(n):
    J = fmpq_mat([[int(k == j+1)-int(k == j-1) for k in range(n)] for j in range(n)])
    R = fmpq_mat(n, n)
    for j in range(n//2):
        R[2*j, j] = R[2*j, n-1-j] = Q(1, 4 if j else 2)
        if j:
            R[2*j, j-1] = R[2*j, n-j] = Q(-1, 4)
        R[2*j+1, j], R[2*j+1, n-1-j] = Q(1, 2), Q(-1, 2)
    W = R*J*R.transpose()
    coeff, pivots = [], []
    for j in range(n//2):
        c = Q(-1, n//2-j)
        w = [Q(0)]*j+[1+i//2*c if i % 2 == 0 else ((i+1)//2)*c
                      for i in range(n//2-j)]
        out = [sum(W[2*i, 2*k+1]*v for k, v in enumerate(w))
               for i in range(n//2)]
        assert out[j] and not any(out[j+1:])
        pivots.append(out[j])
        h = sum((2*i+1-n)*v for i, v in enumerate(w))
        assert h < 0
        coeff.append(h)
    return W, coeff, pivots


def metric(n, a):
    # Compute the exact full integrals, using neither large-a truncations nor fits.
    left, den = normalized(n, 2)
    right, ref = normalized(n, 0)
    assert den == ref
    ell = 2*n+2
    rows = []
    for j in range(n//2):
        def E(src, k):
            r = (src[j][k]+src[~j][k])/2
            return (r-(src[j-1][k]+src[-j][k])/2)/2 if j else r

        def O(src, k):
            return (src[j][k+1]-src[~j][k+1])/2

        for fun, degree in ((E, 2*j+2 if j else 0), (O, 2*j+3)):
            rows.append([f*(a**(ell+degree)) for f in
                         (fun(left, 0), fun(left, 1)-fun(right, 1))])
    unit = den.leading_coefficient()
    d = (den/unit)(x+a)
    f, h = ([r[j](x+a)/unit for r in rows] for j in (0, 1))
    # Reduce the common denominator where possible, to shorten the linear system.
    g = d
    for p in f+h:
        g = g.gcd(p)
    d, f, h = d//g, [p//g for p in f], [p//g for p in h]
    z, inv, _ = d(-x).xgcd(d)
    assert z == P(1)
    m = d.degree()
    seq = []
    for _ in range(2*m-1):
        seq.append(inv[m-1]/a)
        inv = (inv*x) % d
    A = fmpq_mat([[v[i] for i in range(m)] for v in f+h])
    B = fmpq_mat([[(-1)**i*v[i] for i in range(m)] for v in f])
    L = A*fmpq_mat([seq[j:j+m] for j in range(m)])*B.transpose()
    return (fmpq_mat(L.tolist()[:n]),
            fmpq_mat(L.tolist()[n:]))


def number(y):
    return mp.mpf(int(y.p))/int(y.q)


def inspect(n, a):
    mp.dps = 150
    W, coeff, pivots = path(n)
    g, d = metric(n, a)
    exponents = [0]+list(range(3, n+2))
    L = 2*n+2

    def moment(r, s):
        return Q(factorial(2*L+r+s-2), 2**(2*L+r+s-1)
                 *factorial(L+r-1)*factorial(L+s-1))

    def matrix(M):
        return mp.matrix([[number(y) for y in r] for r in M.tolist()])

    A = mp.diag([a**k for k in exponents])
    Li = mp.cholesky(matrix(g))**-1
    omega, U = mp.eighe(1j*Li*A*matrix(W)*A*Li.T)
    V = Li.T*U
    b = 1j*V.H*matrix(d-d.transpose())*V/2
    errors = []
    last = Q(1)
    for j in range(n//2):
        i = n//2+j
        js = exponents[:2*j+2]
        det = fmpq_mat([[moment(r, s) for s in js] for r in js]).det()
        q = mp.sqrt(number(det/last))
        gain = fmpq_mat([[moment(r, s) for s in js[:-1]]
                         for r in js[:-2]+[2 if j else 0]]).det()/last
        last = det
        predicted = abs(number(pivots[j]))*a**sum(js[-2:])/q
        slope = (4 if j else 1)*abs(number(gain*coeff[j]))*a**max(3, 2*j+1)/q
        errors.extend([abs(omega[i]/predicted-1), abs(abs(b[i, i])/slope-1)])
    print('n', n, 'a', a, 'max relative error', mp.nstr(max(errors), 6))
    return max(errors)


if __name__ == '__main__':
    determinant_check()
    for n in range(2, 65, 2):
        path(n)
    print('exact determinant verified, paths checked at even n=2..64', flush=True)
    for n in (2, 4, 6, 8, 10):
        first, second = (inspect(n, a) for a in (1000, 100000))
        assert second < first/1000 and second < 1.e-4
