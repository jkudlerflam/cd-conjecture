"""Exact rational sign tests for the equal-amplitude, first-order fast chain."""
from itertools import product
from math import prod
from pathlib import Path
import json

from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly

from beta import probabilities
from quarter_split import WALL
import ten
import twelve


class Rat:
    """Rational function of a single indeterminate, reduced at each operation."""
    def __init__(self, a, b=1):
        if isinstance(a, Rat):
            self.a, self.b = a.a, a.b
            return
        a, b = Poly(a), Poly(b)
        assert b
        g = a.gcd(b)
        a, b = a//g, b//g
        scale = b.leading_coefficient()
        self.a, self.b = a/scale, b/scale

    def __neg__(self):
        return Rat(-self.a, self.b)

    def __add__(self, x):
        x = Rat(x)
        return Rat(self.a*x.b+self.b*x.a, self.b*x.b)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-Rat(x))

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        x = Rat(x)
        return Rat(self.a*x.a, self.b*x.b)

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = Rat(x)
        return Rat(self.a*x.b, self.b*x.a)

    def __rtruediv__(self, x):
        return Rat(x)/self

    def positive(self):
        assert self.a.degree() == self.b.degree()
        for poly in (self.a, self.b):
            assert all(c > 0 for c in poly.coeffs())
        return self.a.degree()


def channel(k, j):
    """Use p or sqrt(2)q. Return det D, sqrt(2) z D11, sqrt(2) z, D11."""
    A = 2*k+Q(3, 4)
    D = A*A-k*k/2
    N = k+1-Q(j, 2)
    z = ((1+j)*A-N)*k/D
    def coeff(x, y):
        if x == y == 0:
            return (A*N-(1+j)*k*k/2)/D
        a, b = (1+Q(s, 2) if s else 0 for s in (x, y))
        u = k*k*(1/(2*k+a)+1/(2*k+b))
        h = 1+2*k+a+b-u
        f = u*u/(h*h-Q(1, 4))
        d = 1+2*k-u-f*h
        return (d-(f+j)/2)/(d*d-(1+f*f)/4)
    def joint(i, l):
        return sum(x**i*y**l*(coeff(x, y)-coeff(x, 0)-coeff(0, y)+coeff(0, 0))
                   for x, y in product((1, -1), repeat=2))/4
    v, w, b = joint(0, 0), joint(0, 1), joint(1, 1)
    cross = joint(1, 0)-w
    assert (not cross.a) if isinstance(k, Rat) else cross == 0
    return v*b-w*w, z*b, z, b


def signs():
    # k=(1+2x)/(10+10x), x>=0 including the point at infinity
    k = Rat(Poly([1, 2]), Poly([10, 10]))
    p, sp, zp, _ = channel(k, 0)
    q, sq, zq, _ = channel(k, 1)
    print("sign degrees", [v.positive() for v in [-sp, -zp, -q, sq, zq]])
    print("p exterior range", (zp+Q(1, 50)).positive(), (-zp-Q(1, 150)).positive())
    for k in (Q(1, 10), Q(1, 5)):
        a, b, *_ = channel(k, 0)
        c, d, *_ = channel(k, 1)
        values = []
        for eta, corr in product((Q(123, 100), Q(3, 2)), (Q(43, 100), Q(1))):
            z = 2*eta*arb(a)+arb(c)-arb(corr)*(2*eta*arb(b)+arb(d))/arb(2).sqrt()
            values.append(z)
        print('k', k, 'corner min', min(values).str(9), 'max', max(values).str(9))
        assert min(values) > 0 if k == Q(1, 10) else max(values) < 0


def path_check(n, h, m, field, weight):
    p = probabilities(n, h, m, field)
    d = [1-x for x in p]
    w = prod(d[1::2])/prod(d[2:-1:2])
    lower = w/(w*w+(d[1]+d[-2])**2).sqrt()
    scale = d[0]*d[-1]/w
    print('n', n, 'weight', weight, 'corr lower', lower.str(13), 'scale', scale.str(13))
    assert lower > arb('.43') and arb('.99') < scale < arb('1.01')
    eta = -Q(int(weight.numerator), int(weight.denominator))
    assert Q(123, 100) <= eta <= Q(3, 2)


if __name__ == "__main__":
    ctx.prec = 2944
    signs()
    path_check(10, ten.H, ten.M, 0, ten.WEIGHT)
    path_check(12, twelve.H, twelve.M, twelve.FIELD, twelve.WEIGHT)
    for n in (10, 12):
        row = json.loads(Path(__file__).with_name('quarter_split.json').read_text())[str(n)]
        path_check(n, tuple(2*x for x in row[:4]), 2*row[4], 2*row[5], WALL[n])
