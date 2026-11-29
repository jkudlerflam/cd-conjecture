"""Certify a scoped n=4 failure directly by expanding physical determinant rows.

All coefficients are reconstructed from the two-cell literal signed words;
no inverse hopping, continuation search, or fitted determinant is used.
"""
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from certify import clock, det, physical_background
from literal_reduction import literal_reduction
from quadratic_field import approximate, bounds


def main():
    n = 4
    offset, weights = clock(n)
    hop, _ = literal_reduction(n, offset+Q(1, 16))
    t = [[(v, Q(0)) for v in row] for row in hop]
    transpose = [list(row) for row in zip(*t)]
    fields = {'L': Q(0), 'R': Q(0)}
    a, _ = physical_background(n, weights, fields, {'L': (1, 0), 'R': (0, 0)})
    b, _ = physical_background(n, weights, fields, {'L': (0, 3), 'R': (0, -5)})
    leading, im = det(t)
    assert leading != 0 and im == 0

    def replace_rows(replacements):
        # Replace distinct rows before evaluating the determinant.
        re, im = det([replacements.get(i, t[i]) for i in range(n)])
        return re/leading, im/leading

    def linear(m):
        v = [replace_rows({i: m[i]}) for i in range(n)]
        return tuple(sum(z[k] for z in v) for k in (0, 1))

    def quadratic(left, right):
        v = [replace_rows({i: left[i], j: right[j]}) for i, j in combinations(range(n), 2)]
        return tuple(sum(z[k] for z in v) for k in (0, 1))

    a7x, x_im = linear(a)
    y_re, a7y = linear(b)
    a60, base_im = linear(transpose)
    a6xx, xx_im = quadratic(a, a)
    a6yy, yy_im = quadratic(b, b)
    assert x_im == y_re == base_im == xx_im == yy_im == 0
    assert quadratic(a, b)[0] + quadratic(b, a)[0] == 0
    assert a7x != 0 and a7y != 0
    # If all eight roots lie on |z|=1, elementary symmetric sums imply
    # |a7/d|<=8 and |a6/d|<=28. The former bounds x^2 and y^2 separately.
    # Both quadratic ranges include zero; enclosing their sum is sufficient.
    xx = a6xx*(Q(8)/a7x)**2
    yy = a6yy*(Q(8)/a7y)**2
    lo = bounds(a60)[0] + min(Q(0), bounds(xx)[0]) + min(Q(0), bounds(yy)[0])
    hi = bounds(a60)[1] + max(Q(0), bounds(xx)[1]) + max(Q(0), bounds(yy)[1])
    assert lo > 28 or hi < -28
    minimum = min(abs(lo), abs(hi))
    result = dict(n=4, delta='1/16', fields=['0', '0'],
                  swaps=['x+3iy', '-5iy'], x_and_y='arbitrary real in tau units',
                  degree=8, leading_nonzero=True,
                  normalized_a7=dict(real_x=approximate(a7x), imag_y=approximate(a7y)),
                  normalized_real_a6=dict(constant=approximate(a60),
                    x_squared=approximate(a6xx), y_squared=approximate(a6yy)),
                  real_a6_enclosure_if_abs_a7_at_most_8=[float(lo), float(hi)],
                  abs_a6_rational_floor=str((minimum*10).numerator//(minimum*10).denominator)+"/10",
                  eight_unit_roots_require_abs_a6_at_most=28,
                  scope="No eight unit roots in this two-real-parameter n=4 slice at the stated fixed mass.")
    dest = Path(__file__).with_suffix('.json')
    dest.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
