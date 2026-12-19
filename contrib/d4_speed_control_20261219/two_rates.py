"""Rational cancellation of the two-turn amplitude and the critical beta tuning."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json

from flint import arb, ctx
from beta import critical, probabilities
from quarter_split import check, model, denom
from quarter import coeff, det


def joint(second):
    def delta(x, y):
        return (coeff(x, y, second)-coeff(x, 0, second)
                -coeff(0, y, second)+coeff(0, 0, second))
    def field(i, j):
        return sum(x**i*y**j*delta(x, y) for x, y in product((1, -1), repeat=2))/4
    assert field(0, 1) == field(1, 0)
    return field(0, 0), field(0, 1), field(1, 1)


def wall():
    p, q = joint(0), joint(1)   # q here uses the output sqrt(2) q
    u = q[2]/p[2]
    a, b, c = (x-u*y for x, y in zip(q, p))
    assert c == 0 and b != 0
    d = a*c-b*b
    g2 = 4*det(1)/d
    assert g2 > 0 and g2*d == 4*det(1)
    assert p[0]*p[2]-p[1]**2 == det(0) > 0
    amp2 = g2*(2-2*u+u*u)
    for label, x in [('u', u), ('D01', b), ('d*', d), ('r^2', g2), ('source^2', amp2)]:
        assert isinstance(x, Fraction)
        print(label, x, float(x))
    print('source modulus', (arb(amp2.numerator)/amp2.denominator).sqrt().str(15))
    return u, g2


def example(n):
    row = json.loads(Path(__file__).with_name('quarter_split.json').read_text())[str(n)]
    p = probabilities(n, tuple(2*x for x in row[:4]), 2*row[4], 2*row[5])
    tune, speed = critical(p)
    assert tune.rel_accuracy_bits() > 100 and speed.rel_accuracy_bits() > 100
    print('n', n, 'a/e', tune.str(16), 'v/e', speed.str(16))
    slow = check(n, model, denom)
    a, b = arb.pi()/(12*speed), arb.pi()/12*sum(1/x for x in slow)
    assert min(a.rel_accuracy_bits(), b.rel_accuracy_bits()) > 85
    print('D_F', a.str(14), 'D_S', b.str(14))


if __name__ == '__main__':
    ctx.prec = 2944
    wall()
    for length in (10, 12):
        example(length)
