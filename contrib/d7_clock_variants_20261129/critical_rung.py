"""Four-flavour critical-rung calculation and rational finite example.

The common physical factor lambda^2 g^2 |v_0 v_n|^2 is removed.
Uses the full endpoint Gram and rational Sturm routines from the clock
researcher's check. NumPy is used only for physical-velocity diagnostics.
Run from any directory with Python 3.10+ and NumPy.
"""

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

from clock.check_rungs import (
    cross_gram, hermitian_determinant, hopping, interpolate, sturm, variations,
)


def polynomial_value(coefficients, value):
    total = 0
    for coefficient in reversed(coefficients):
        total = total * value + coefficient
    return total


def reduce_at_exception(coefficients):
    """Remainder in Q[t] at 3t^2 - 11t + 13 = 0."""
    constant, linear = Fraction(0), Fraction(0)
    for coefficient in reversed(coefficients):
        constant, linear = (coefficient - 13 * linear / 3,
                            constant + 11 * linear / 3)
    return [str(constant), str(linear)]


def exceptional_moments():
    # Row/column kernels of the m=2 lower-left matrix C(t) are
    # (-C01,C00) and (-conj(C10),conj(C00)), respectively.
    h = [[math.comb(2*i+2*j+2, 2*i+1) for j in range(3)] for i in range(4)]
    c = [[np.array([h[i+1][j], -h[i][j]], dtype=object)
          for j in range(3)] for i in range(3)]
    mult = np.polynomial.polynomial.polymul
    leading_det = mult(c[0][0], c[1][1]) - mult(c[0][1], c[1][0])
    assert list(leading_det) == [104, -88, 24]
    # Conjugation sends t to 11/3-t.
    conjugate00 = [c[0][0][0] + Fraction(11, 3)*c[0][0][1], -c[0][0][1]]
    left = mult(conjugate00, mult(c[0][0], c[2][1]) - mult(c[0][1], c[2][0]))
    right = mult(conjugate00, mult(c[0][0], c[1][2]) - mult(c[1][0], c[0][2]))
    answer = dict(lower_left_det_ascending=[int(x) for x in leading_det],
                  left_kernel_coefficient_1_t=reduce_at_exception(left),
                  right_kernel_coefficient_1_t=reduce_at_exception(right))
    assert answer['left_kernel_coefficient_1_t'] == ['112', '-80']
    assert answer['right_kernel_coefficient_1_t'] == ['872/3', '0']
    return answer


def finite_example():
    n, mass, walk = 4, Fraction(2), Fraction(1, 4)
    x = (walk / (2*mass))**2
    ell_re, ell_im = x * Fraction(19, 10), x
    real, imag = hopping(cross_gram(n, mass, walk), 1, ell_re, ell_im)
    values = [hermitian_determinant(real, imag, 1-t*t, 2*t) for t in range(2*n+1)]
    poly = interpolate(values)
    chain = sturm(poly)
    minus, plus = variations(chain, -1), variations(chain, 1)
    assert len(poly) == 9 and minus - plus == 4 and len(chain[-1]) == 1
    # Four disjoint sign changes plus the Sturm count isolate every unit root.
    search_grid = [Fraction(i, 10) for i in range(-100, 101)]
    brackets = []
    for lo, hi in zip(search_grid[:-1], search_grid[1:]):
        if polynomial_value(poly, lo) * polynomial_value(poly, hi) < 0:
            for _ in range(42):
                mid = (lo + hi) / 2
                if polynomial_value(poly, lo) * polynomial_value(poly, mid) < 0:
                    hi = mid
                else:
                    lo = mid
            assert polynomial_value(poly, hi) * polynomial_value(poly, lo) < 0
            brackets.append((lo, hi))
    assert len(brackets) == 4
    transfer = np.array(real, float) + 1j*np.array(imag, float)
    diagnostics = []
    for lo, hi in brackets:
        angle = 2 * math.atan(float((lo+hi)/2))
        phase = np.exp(1j*angle)
        bloch = phase*transfer + phase.conjugate()*transfer.conj().T
        eig, vec = np.linalg.eigh(bloch)
        loc = np.argmin(abs(eig))
        mode = vec[:, loc]
        derivative = 1j*(phase*transfer - phase.conjugate()*transfer.conj().T)
        speed = np.vdot(mode, derivative @ mode).real
        diagnostics.append(dict(tangent_bracket=[str(lo), str(hi)], angle=angle,
                                normalized_physical_cell_slope=float(speed),
                                null_residual=float(np.linalg.norm(bloch @ mode))))
    return dict(n=n, a=str(mass), w=str(walk), r="1", x=str(x),
                ell_re=str(ell_re), ell_im=str(ell_im), normalized_background=0,
                tangent_polynomial_ascending=poly, sturm_variations=[minus, plus],
                gcd_degree=len(chain[-1])-1, k_pi_zero=False,
                simple_unit_roots=4, pair_sum_margin=0, roots=diagnostics)


def main():
    result = dict(critical_kernel=exceptional_moments(), finite_example=finite_example())
    output = Path(__file__).with_suffix('.json')
    output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
