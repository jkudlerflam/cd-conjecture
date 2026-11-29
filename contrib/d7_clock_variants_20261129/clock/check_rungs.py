"""Exact small-carrier determinant checks for the two-sided d=7 conversion.

Run from any directory with Python 3.10+. Only standard-library arithmetic
and the repository's existing rational linear algebra are used.
"""

from fractions import Fraction as Q
from itertools import permutations
from math import factorial, gcd, lcm
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
RULES = HERE.parents[1] / "unbounded_smaller_d_20261128" / "compression_rules"
sys.path.insert(0, str(RULES))
from exact_seed7 import inverse, matmul, scalar_hopping, transpose


def cross_gram(n, mass, walk, active_left_cost=0):
    """Full endpoint cross Gram, including a legal-cell P_L ⊗ P_exc cost."""
    size = n + 1
    active = [[(mass + active_left_cost * (i > 0)) * (i == j)
               - walk * (abs(i-j) == 1)
               for j in range(size)] for i in range(size)]
    h2 = [[active[p // size][q // size] * (p % size == q % size)
           + active[p % size][q % size] * (p // size == q // size)
           for q in range(size**2)] for p in range(size**2)]
    resolvent = inverse(h2)
    source = n * size
    x = [row[source] for row in resolvent]
    left = [[value * (p // size == i) for i in range(size)]
            for p, value in enumerate(x)]
    right = [[value * (p % size == j) for j in range(size)]
             for p, value in enumerate(x)]
    return [[2 * value for value in row]
            for row in matmul(transpose(left), matmul(resolvent, right))]


def hopping(gram, right, left_re, left_im):
    """Return the real and imaginary entries for balanced signed ports."""
    n = len(gram) - 1
    real = []
    imag = []
    for i in range(n):
        real_row = []
        imag_row = []
        for j in range(n):
            value = -right**2 * gram[i][j]
            value += right * left_re * (gram[i][j+1] + gram[i+1][j])
            value -= (left_re**2 + left_im**2) * gram[i+1][j+1]
            real_row.append(value)
            imag_row.append(right * left_im * (gram[i][j+1] - gram[i+1][j]))
        real.append(real_row)
        imag.append(imag_row)
    return real, imag


def hermitian_determinant(real, imag, cosine, sine):
    """Evaluate det[(T+T*) cosine + i(T-T*) sine] in Q(i), * = adjoint."""
    n = len(real)
    total_real = Q(0)
    total_imag = Q(0)
    for perm in permutations(range(n)):
        inversions = sum(perm[j] > perm[i] for i in range(n) for j in range(i))
        re, im = (-1)**inversions, Q(0)
        for i, j in enumerate(perm):
            a = cosine * (real[i][j] + real[j][i]) - sine * (imag[i][j] + imag[j][i])
            b = cosine * (imag[i][j] - imag[j][i]) + sine * (real[i][j] - real[j][i])
            re, im = re*a - im*b, re*b + im*a
        total_real += re
        total_imag += im
    assert total_imag == 0
    return total_real


def primitive(coeff):
    """Scale rational ascending-power coefficients by a positive constant."""
    coeff = list(coeff)
    while coeff and not coeff[-1]:
        coeff.pop()
    if not coeff:
        return []
    denominator = lcm(*(Q(x).denominator for x in coeff))
    integers = [int(x * denominator) for x in coeff]
    common = gcd(*integers)
    return [x // common for x in integers]


def interpolate(values):
    """Convert Newton forward differences at 0,1,... into monomials."""
    diff = values[:]
    result = [Q(0)] * len(diff)
    basis = [1]
    for j in range(len(values)):
        for i, coef in enumerate(basis):
            result[i] += diff[0] * coef / factorial(j)
        diff = [b - a for a, b in zip(diff, diff[1:])]
        basis = [a - j*b for a, b in zip([0]+basis, basis+[0])]
    return primitive(result)


def sturm(poly):
    derivative = [i * poly[i] for i in range(1, len(poly))]
    sequence = [poly, primitive(derivative)]
    while sequence[-1]:
        a, b = [Q(x) for x in sequence[-2]], sequence[-1]
        while len(a) >= len(b):
            shift = len(a) - len(b)
            quotient = a[-1] / b[-1]
            for j, value in enumerate(b):
                a[shift+j] -= quotient * value
            while a and a[-1] == 0:
                a.pop()
        sequence.append(primitive([-x for x in a]))
    return sequence[:-1]


def variations(seq, side):
    signs = [int(poly[-1] * side**(len(poly)-1) > 0) for poly in seq]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def certificate(gram, right, left_re, left_im):
    real, imag = hopping(gram, right, left_re, left_im)
    n = len(real)
    values = [hermitian_determinant(real, imag, 1-t*t, 2*t) for t in range(2*n+1)]
    poly = interpolate(values)
    # Leading coefficient also evaluates the k=pi projective point.
    assert len(poly) == 2*n+1
    assert (poly[-1] > 0) == (hermitian_determinant(real, imag, -1, 0) > 0)
    sequence = sturm(poly)
    minus, plus = variations(sequence, -1), variations(sequence, 1)
    assert minus-plus == 2*(n % 2)
    if n % 2:
        assert len(sequence[-1]) == 1
    return dict(n=n, r=str(right), ell_re=str(left_re), ell_im=str(left_im),
                tangent_polynomial_ascending=poly, sturm_minus_infinity=minus,
                sturm_plus_infinity=plus, finite_real_roots=minus-plus,
                gcd_degree=len(sequence[-1])-1, k_pi_is_root=False)


def main():
    # Nontrivial convention check in the old one-rung, walk-one normalization.
    old = scalar_hopping(2, Q(2))
    old_re, old_im = hopping(cross_gram(2, Q(2), Q(1)), 1, 0, 0)
    assert old_re == old and all(not x for row in old_im for x in row)
    mass, walk = Q(2), Q(1, 4)
    examples = []
    for n in range(1, 5):
        gram = cross_gram(n, mass, walk)
        examples.append(certificate(gram, Q(1), Q(1, 2), Q(1)))
        if n in (3, 4):
            for right, left, left_imag in [(1, 0, 0), (0, 1, 0), (1, 1, 0), (1, -1, 0)]:
                examples.append(certificate(gram, right, left, left_imag))
    result = dict(mass=str(mass), active_walk=str(walk), x=str((walk/(2*mass))**2),
                  ports="WW -> BA: +lambda, WW -> AB: -lambda",
                  vacuum_walk=1, weak_background=0,
                  old_n2_one_rung_exact_T_match=True,
                  determinant_units="lambda^2 g^2 |v_n v_0|^2 removed", cases=examples)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
