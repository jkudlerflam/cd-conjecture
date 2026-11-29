"""Certify the n=5 symbol for rational physical controls and a cubic W clock.

Usable for a partial or a full set of simple roots. Each sign interval
encloses the true algebraic coefficient. Both Cayley charts are exhausted.
"""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

from certify import (add_band_inertias, evaluate, interval_eval, lagrange_basis, quotient,
                     sqrt_lower, summary_roots, symbol_polynomials, times)
from physical import carrier_hopping, gaussian_det, inverse, matrix_at, onsite_matrix


def cubic_clock(bits):
    # r=2cos(2pi/7), unique root in (1,3/2) of f=r^3+r^2-2r-1.
    poly = [-1, -2, 1, 1]
    lo, hi = F(1), F(3, 2)
    for _ in range(bits):
        mid = (lo+hi)/2
        if evaluate(poly, mid) < 0:
            lo = mid
        else:
            hi = mid
    assert evaluate(poly, lo) < 0 < evaluate(poly, hi)
    mid = (lo+hi)/2
    half = [(2-mid)/14, (4-mid*mid)/14, (1+mid+mid*mid)/14]
    weights = half+half[::-1]
    assert sum(weights) == 1 and min(weights) > 0
    error = (1+2*hi)*(hi-lo)/28
    return weights, (lo, hi), error


def round_out(box, bits):
    lo, hi = box
    magnitude = max(abs(lo), abs(hi))
    if not magnitude:
        return F(0), F(0)
    exponent = magnitude.numerator.bit_length()-magnitude.denominator.bit_length()-bits
    unit = F(2)**exponent
    return (lo//unit)*unit, -((-hi)//unit)*unit


def coefficient_enclosures(t, m, err, bits):
    """Interpolate a rational centre and enclose the true coefficient errors."""
    n = len(m)
    p, c = symbol_polynomials(t, m)
    grid = list(range(-n, n+1))
    p_errors, c_errors = [F(0)]*len(p), [F(0)]*len(c)
    for x, basis in zip(grid, lagrange_basis(grid)):
        d = matrix_at(t, m, x)
        norm = max(sum(abs(re)+abs(im) for re, im in row) for row in d)
        perturbation = (1+x*x)*err
        # Weyl bounds every eigenvalue change by perturbation. Each product
        # change is bounded by the remaining terms of its binomial expansion.
        det_error = (norm+perturbation)**n-norm**n
        p_errors = [old+abs(v)*det_error for old, v in zip(p_errors, basis)]
    interior = grid[1:-1]
    for x, basis in zip(interior, lagrange_basis(interior)):
        d = matrix_at(t, m, x)
        norm = max(sum(abs(re)+abs(im) for re, im in row) for row in d)
        perturbation = (1+x*x)*err
        cof_error = n*((norm+perturbation)**(n-1)-norm**(n-1))
        c_errors = [old+abs(v)*cof_error for old, v in zip(c_errors, basis)]
    return ([round_out((x-e, x+e), bits) for x, e in zip(p, p_errors)],
            [round_out((x-e, x+e), bits) for x, e in zip(c, c_errors)])


def strict_sign(interval):
    lo, hi = interval
    return 1 if lo > 0 else -1 if hi < 0 else 0


def isolate_chart(poly, bits):
    """Cover [-1,1] by exact exclusions or sign-changing monotone intervals."""
    derivative = [(i*lo, i*hi) for i, (lo, hi) in enumerate(poly) if i]
    left, right = F(-1), F(1)
    sign_at = lambda x: strict_sign(interval_eval(poly, (x, x)))
    sl, sr = sign_at(left), sign_at(right)
    assert sl and sr, 'Unresolved chart seam; use a rotated Cayley chart.'
    todo = [(left, right, sl, sr, 0)]
    boxes, checks = [], dict(range_exclusions=0, monotone_exclusions=0, simple_brackets=0,
                             max_subdivision_depth=0)
    while todo:
        a, b, sa, sb, depth = todo.pop()
        checks['max_subdivision_depth'] = max(checks['max_subdivision_depth'], depth)
        if strict_sign(interval_eval(poly, (a, b))):
            checks['range_exclusions'] += 1
            continue
        monotone = strict_sign(interval_eval(derivative, (a, b)))
        if monotone and sa == sb:
            checks['monotone_exclusions'] += 1
            continue
        if monotone and b-a <= F(1, 2**bits):
            assert sa == -sb
            boxes.append((a, b))
            checks['simple_brackets'] += 1
            continue
        assert depth <= bits+90, 'Rounded coefficient enclosure unresolved; increase --clock-bits.'
        for numerator, denominator in [(1, 2), (1, 3), (2, 3)]:
            x = a+F(numerator, denominator)*(b-a)
            sx = sign_at(x)
            if sx:
                break
        else:
            raise ArithmeticError('Unable to separate an interior test sign.')
        if monotone:
            # Each discarded half is root-free by strict monotonicity.
            checks['monotone_exclusions'] += 1
            if sa != sx:
                todo.append((a, x, sa, sx, depth+1))
            else:
                todo.append((x, b, sx, sb, depth+1))
        else:
            todo.extend([(a, x, sa, sx, depth+1), (x, b, sx, sb, depth+1)])
    return sorted(boxes), checks


def residual_pair(p, boxes):
    """Enclose the two nonreal Cayley roots by Vieta after the eight real ones."""
    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    def subtract(x, y):
        return x[0]-y[1], x[1]-y[0]

    def square(x):
        lower = 0 if x[0] <= 0 <= x[1] else min(z*z for z in x)
        return F(lower), max(z*z for z in x)

    def sqrt_bounds(x):
        assert x[0] > 0
        return sqrt_lower(x[0], 60), sqrt_lower(x[1], 60)+F(1, 10**60)

    one = (F(1), F(1))
    real_sum, real_e2 = (F(0), F(0)), (F(0), F(0))
    for chart, a, b in boxes:
        q = (a, b) if chart == 'tan' else quotient(one, (a, b))
        real_e2 = add(real_e2, times(real_sum, q))
        real_sum = add(real_sum, q)
    total_sum = quotient((-p[-2][1], -p[-2][0]), p[-1])
    total_e2 = quotient(p[-3], p[-1])
    missing_sum = subtract(total_sum, real_sum)
    missing_product = subtract(subtract(total_e2, real_e2), times(real_sum, missing_sum))
    re = tuple(v/2 for v in missing_sum)
    im = sqrt_bounds(subtract(missing_product, square(re)))
    modulus = sqrt_bounds(quotient(add(square(subtract(one, im)), square(re)),
                                   add(square(add(one, im)), square(re))))
    outside = quotient(one, modulus)
    # Distinct reciprocal moduli correspond to z=(1+iq)/(1-iq).
    assert 0 < modulus[0] <= modulus[1] < 1 < outside[0]
    return dict(cayley_real_part=[str(v) for v in re], cayley_positive_imag_part=[str(v) for v in im],
                inside_bloch_modulus=[str(v) for v in modulus],
                inside_modulus_decimal=float(sum(modulus)/2), outside_bloch_modulus=[str(v) for v in outside],
                outside_modulus_decimal=float(sum(outside)/2))


def next_highest_harmonic(t, m, onsite_error):
    """F_(n-1)/F_n = tr(T^-1 M), with a certified modulus lower bound."""
    n = len(t)
    ti = inverse(t)
    components = [sum(ti[i][j]*m[j][i][k] for i in range(n) for j in range(n)) for k in [0, 1]]
    norm = max(sum(abs(x) for x in row) for row in ti)
    norm = max(norm, max(sum(abs(x) for x in col) for col in zip(*ti)))
    error = n*norm*onsite_error
    lower = sqrt_lower(sum(x*x for x in components), 50)-error
    return dict(modulus_lower_bound=str(lower), modulus_lower_decimal=float(lower),
                all_unit_circle_necessary_ceiling=2*n)


def certify(data, clock_bits=320, root_bits=80):
    assert data['n'] == 5
    mass, mu, eta = (F(data[key]) for key in ['mass', 'mu', 'eta'])
    kl, kr = list(map(F, data['kappaL'])), list(map(F, data['kappaR']))
    weights, rbox, weight_error = cubic_clock(clock_bits)
    assert mass > 0 and mass**2 > 2+rbox[1]
    t = carrier_hopping(5, mass)
    det_t, im = gaussian_det([[(x, 0) for x in row] for row in t])
    assert im == 0 and det_t
    m = onsite_matrix(weights, mu, eta, kl, kr)
    # Each profile is a sum of at most six clock probabilities. A Hermitian
    # tridiagonal row has one field contribution and at most two exchanges.
    norm_error = 6*weight_error*(abs(eta)+2*sum(abs(v) for v in kl+kr))
    p, c = coefficient_enclosures(t, m, norm_error, clock_bits-32)
    assert strict_sign(p[-1]), 'Could not exclude k=pi for this algebraic tuple.'
    boxes, audit = [], {}
    for chart, coeff in [('tan', p), ('cot', p[::-1])]:
        chart_boxes, counts = isolate_chart(coeff, root_bits)
        boxes.extend((chart, a, b) for a, b in chart_boxes)
        audit[chart] = counts
    roots = summary_roots(boxes, p, c)
    add_band_inertias(roots, t, m, norm_error)
    harmonic = next_highest_harmonic(t, m, norm_error)
    if len(boxes) == 8:
        roots['residual_complex_pair'] = residual_pair(p, boxes)
    mags2 = [mu**2, (mu+eta)**2, sum(x*x for x in kl), sum(x*x for x in kr)]
    quadratures = [abs(x) for x in [mu, mu+eta, *kl, *kr] if x]
    return dict(controls=data, physical_states=7, clock_bits=clock_bits, root_bits=root_bits,
                cubic_root_bracket=[str(x) for x in rbox],
                rational_centre_onsite_error_bound=str(norm_error),
                T=[[str(x) for x in row] for row in t], detT=str(det_t),
                P_coefficient_intervals=[[str(x) for x in v] for v in p],
                C_coefficient_intervals=[[str(x) for x in v] for v in c],
                finite_polynomial_degree=10, k_pi_multiplicity=0, finite_nonreal_degree=10-len(boxes),
                simple_real_momenta=len(boxes), charts=audit, **roots,
                next_highest_harmonic=harmonic,
                weak_matrix_unit_magnitude_ratio=math.sqrt(float(max(mags2)/min(x for x in mags2 if x))),
                weak_real_quadrature_magnitude_ratio=float(max(quadratures)/min(quadratures)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('-o', '--output', type=Path)
    parser.add_argument('--clock-bits', type=int, default=320)
    parser.add_argument('--root-bits', type=int, default=80)
    args = parser.parse_args()
    result = certify(json.loads(args.input.read_text(), parse_float=str), args.clock_bits, args.root_bits)
    text = json.dumps(result, indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
