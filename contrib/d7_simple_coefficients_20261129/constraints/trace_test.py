"""Exact Vieta-coefficient exclusions for sparse three- and four-flavour bonds.

All arithmetic after positive Green-function bracketing uses outward-rounded
fixed-point intervals. The only import from the previous seed is its rational
scalar carrier contraction, evaluated at the two mass endpoints.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations
import json
from math import comb, isqrt
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / 'unbounded_smaller_d_20261128' / 'compression_rules'))
from exact_seed7 import scalar_hopping

UNIT = 1 << 112


@dataclass(frozen=True)
class Box:
    lo: int
    hi: int

    def __post_init__(self):
        assert self.lo <= self.hi

    @classmethod
    def enclose(cls, lo, hi=None):
        hi = lo if hi is None else hi
        a, b = Fraction(lo) * UNIT, Fraction(hi) * UNIT
        return cls(a.numerator // a.denominator, -((-b.numerator) // b.denominator))

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        corners = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Box(min(corners) // UNIT, -((-max(corners)) // UNIT))

    def __truediv__(self, other):
        assert other.lo > 0 or other.hi < 0
        return self * Box.enclose(Fraction(UNIT, other.hi), Fraction(UNIT, other.lo))

    def minabs(self):
        return Fraction(max(0, self.lo, -self.hi), UNIT)

    def maxabs(self):
        return Fraction(max(-self.lo, self.hi), UNIT)


ZERO = Box.enclose(0)
ONE = Box.enclose(1)


def radical(n):
    a = isqrt(n * UNIT**2)
    return Box(a, a + 1)


def det(matrix):
    n = len(matrix)
    total = ZERO
    for perm in permutations(range(n)):
        term = ONE
        for i, j in enumerate(perm):
            term = term * matrix[i][j]
        inversions = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        total = total - term if inversions % 2 else total + term
    return total


def inverse(matrix):
    d = det(matrix)
    n = len(matrix)
    result = []
    for i in range(n):
        row = []
        for j in range(n):
            minor = [[matrix[k][l] for l in range(n) if l != i] for k in range(n) if k != j]
            entry = det(minor) / d
            row.append(-entry if (i + j) % 2 else entry)
        result.append(row)
    return result


def product(a, b):
    return [[sum((x * y for x, y in zip(row, col)), ZERO) for col in zip(*b)] for row in a]


def trace(a):
    return sum((row[i] for i, row in enumerate(a)), ZERO)


def second(a):
    return sum((a[i][i] * a[j][j] - a[i][j] * a[j][i]
                for i in range(len(a)) for j in range(i + 1, len(a))), ZERO)


def clock(n):
    if n == 3:
        w = (Box.enclose(5) - radical(5)) / Box.enclose(20)
        v = Box.enclose(Fraction(1, 2)) - w
        return [w, v, v, w], (ONE + radical(5)) / Box.enclose(2)
    assert n == 4
    return [Box.enclose(Fraction(i, 12)) for i in (1, 3, 4, 3, 1)], radical(3)


def hopping(n, mass):
    lower = scalar_hopping(n, Fraction(mass.lo, UNIT))
    upper = scalar_hopping(n, Fraction(mass.hi, UNIT)) if mass.lo != mass.hi else lower
    return [[Box.enclose(a, b) for a, b in zip(ra, rb)] for ra, rb in zip(lower, upper)]


def swap_matrix(weights, left, right, antisymmetric):
    n = len(weights) - 1
    mat = [[ZERO for _ in range(n)] for _ in range(n)]
    for i in range(n - 1):
        coefficient = (Box.enclose(left) * sum(weights[i+2:], ZERO)
                       + Box.enclose(right) * sum(weights[:i+1], ZERO))
        mat[i][i+1] = coefficient
        mat[i+1][i] = -coefficient if antisymmetric else coefficient
    return mat


FAMILIES = {
    'LL only': ((1, 0), (1, 0)), 'RR only': ((0, 1), (0, 1)),
    'RR = LL': ((1, 1), (1, 1)), 'RR = -LL': ((1, -1), (1, -1)),
    'real LL; imaginary 3 LL - 5 RR': ((1, 0), (3, -5)),
}


def coefficient_bound(n, tinv, b0, real_matrix, imag_matrix):
    x, y = product(tinv, real_matrix), product(tinv, imag_matrix)
    capx, capy = 2*n / trace(x).minabs(), 2*n / trace(y).minabs()
    bound = b0.minabs() - second(x).maxabs()*capx**2 - second(y).maxabs()*capy**2
    return {'floor_lower_bound':bound.numerator // bound.denominator,
            'excluded':bound > comb(2*n, 2)}


def evaluate(n, delta, transfer=None):
    weights, bottom = clock(n)
    mass = Box.enclose(2) if delta is None else bottom + Box.enclose(delta)
    t = hopping(n, mass)
    tinv = inverse(t)
    b0 = trace(product(tinv, list(zip(*t))))
    tests = {}
    if transfer is None:
        for name, (real, imag) in FAMILIES.items():
            tests[name] = coefficient_bound(n, tinv, b0, swap_matrix(weights,*real,False),
                                            swap_matrix(weights,*imag,True))
    else:
        name, vector = transfer
        ul, ur, lr, li, rr, ri = vector
        real = swap_matrix(weights,lr,rr,False)
        for i in range(n):
            passed = sum(weights[i+1:], ZERO)
            real[i][i] = Box.enclose(ul)*passed + Box.enclose(ur)*(ONE-passed)
        tests[name] = coefficient_bound(n, tinv, b0, real, swap_matrix(weights,li,ri,True))
    return {'n': n, 'delta': str(delta) if delta is not None else '2 - 2cos(pi/(n+2))',
            'second_coefficient_cap': comb(2*n, 2), 'families': tests}


def main():
    rows = [evaluate(n, delta) for n, delta in
            ((3, Fraction(1, 16)), (3, Fraction(1, 4)), (3, None), (4, Fraction(1, 16)))]
    for row in rows:
        assert all(row['families'][name]['excluded'] for name in list(FAMILIES)[:4])
    assert rows[-1]['families']['real LL; imaginary 3 LL - 5 RR']['excluded']
    inputs = json.loads((Path(__file__).resolve().parents[1]/'finite_inputs.json').read_text())
    for name in ('tied_n3', 'compact_integer_n3', 'balanced_n3'):
        _, gap, _, values = inputs[name]
        result = evaluate(4, Fraction(gap), (name,list(map(Fraction,values))))
        assert result['families'][name]['excluded']
        rows.append(result)
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
