"""Rational bond synthesis for the six-qubit neighbourhood. See COMPILER.md."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import lcm
from six import CHEAP, SOURCE, TARGET, direct, weight
from verify import D, BD, LC, REAL, IMAG, basis, certificate, target


def rational_matrix(a):
    if len(a) != 25 or any(len(row) != 25 for row in a):
        raise ValueError('expected a 25 by 25 parent matrix')
    return [[Fraction(x) for x in row] for row in a]


def rotate(real, imag=None):
    """Upper coordinates of (O x O) h (O x O)^T as integer lists and denominator."""
    x = rational_matrix(real)
    y = rational_matrix(imag) if imag is not None else [[Fraction(0)]*25 for i in range(25)]
    if any(x[i][j] != x[j][i] or y[i][j] != -y[j][i] for i, j in REAL):
        raise ValueError('parent must be Hermitian')
    den = lcm(*(v.denominator for row in x+y for v in row))
    u, d = basis()
    a = [[u[k//5][i//5]*u[k%5][i%5] for k in range(25)] for i in range(25)]

    def transform(m, positions):
        scaled = [[int(v*den) for v in row] for row in m]
        z = [[sum(b*c for b, c in zip(r, col)) for col in zip(*scaled)] for r in a]
        return [sum(b*c for b, c in zip(z[i], a[j])) for i, j in positions]

    return transform(x, REAL), transform(y, IMAG), den*d**4


def image(ar, ai, den, rows, charges):
    """Equation (3) with common input denominator den."""
    hr = dict.fromkeys(REAL, 0)
    hi = dict.fromkeys(IMAG, 0)
    for s, terms in rows.items():
        m = LC//charges[s]
        for i, a in terms:
            for j, b in terms:
                if i < j:
                    hi[i, j] -= m*(ar[a]*ai[b]-ai[a]*ar[b])
                if i <= j:
                    hr[i, j] -= m*(ar[a]*ar[b]+ai[a]*ai[b])
    r = iter(ar[-113:])
    t = iter(ai[-96:])
    for (j, x, y), positions in direct():
        u = next(r)*LC*den
        v = next(t)*LC*den if x < y else 0
        for k in positions:
            hr[k] += u
            if x < y:
                hi[k] += v
    return list(hr.values()), list(hi.values()), LC*den**2


def nearest(n, d):
    return (2*n+d)//(2*d)


def row_sums(b, z):
    return [sum(t*v for t, v in zip(row, z)) for row in b]


@lru_cache(maxsize=1)
def verified():
    if not __debug__:
        raise RuntimeError('enable Python assertions to run the certificate')
    return certificate()


@dataclass(frozen=True)
class Synthesis:
    moves: tuple
    real: tuple
    imag: tuple
    denominator: int
    iterations: int
    residual: Fraction

    def physical(self, r=1):
        """Real and imaginary 64 by 64 rational parts of (2), R=sqrt(7)*r, T=R^4."""
        if type(r) is not int or r < 1:
            raise ValueError('r must be a positive integer')
        t = 49*r**4
        h = [[[0]*64 for i in range(64)] for k in range(2)]

        def add(i, j, x, y=0):
            h[0][i][j] += x
            if i != j:
                h[0][j][i] += x
                h[1][i][j] += y
                h[1][j][i] -= y

        for i in range(64):
            s = format(i, '06b')
            add(i, i, t*t*weight(s)+t*(s == CHEAP)+7*r*r*(s[:5] == SOURCE))
        add(int('1'+TARGET, 2), int('1'+SOURCE, 2), 7*r*t)
        add(int(TARGET+'1', 2), int(SOURCE+'1', 2), -7*r*t)
        for l, (j, x, z) in enumerate(self.moves):
            add(int(z, 2), int(x, 2), Fraction(t*self.real[l], self.denominator),
                Fraction(t*self.imag[l], self.denominator))
        a, b = iter(self.real[len(self.moves):]), iter(self.imag[len(self.moves):])
        for (j, x, y), positions in direct():
            add(int(x, 2), int(y, 2), Fraction(next(a), self.denominator),
                Fraction(next(b), self.denominator) if x < y else 0)
        return tuple([[Fraction(v) for v in row] for row in part] for part in h)


def compile_bond(real, imag=None, *, digits=30):
    """Certify the normalized logical bond to max real coordinate error <=10^-digits."""
    if type(digits) is not int or digits < 1:
        raise ValueError('digits must be a positive integer')
    x, y, d = rotate(real, imag)
    h, dh = target()
    if (max(abs(p*dh-t*d) for p, t in zip(x, h))*2*10**12 > d*dh
            or max(map(abs, y))*2*10**12 > d):
        raise ValueError('rotated parent lies outside the certified neighbourhood')
    moves, rows, charges, center, br, bi = verified()
    grid = 10**max(32, digits+5)
    den = grid*BD
    base = [k*(den//D) for k in center]
    zr, zi = [0]*len(REAL), [0]*len(IMAG)
    for n in range(4*digits+100):
        ar = [t+v for t, v in zip(base, row_sums(br, zr))]
        ai = row_sums(bi, zi)
        pr, pi, q = image(ar, ai, den, rows, charges)
        er = [s*q-w*d for s, w in zip(x, pr)]
        ei = [s*q-w*d for s, w in zip(y, pi)]
        residual = Fraction(max(map(abs, er+ei)), q*d)
        if residual <= Fraction(1, 10**digits):
            return Synthesis(tuple(moves), tuple(ar), tuple(ai), den, n, residual)
        zr = [t+nearest(s*grid, q*d) for s, t in zip(er, zr)]
        zi = [t+nearest(s*grid, q*d) for s, t in zip(ei, zi)]
    raise ArithmeticError('iteration bound exceeded')
