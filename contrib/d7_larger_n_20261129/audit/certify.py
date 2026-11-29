"""Independent exact leading-symbol certificate for the d=7 n=4 controls.

Usage: python3 certify.py INPUT.json [-o CERTIFICATE.json]
       python3 certify.py --calibrate [-o N3_CALIBRATION.json]
Uses only the standard library. All finite decimal inputs are read exactly.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
import math
from pathlib import Path

from physical import (carrier_hopping, clock_controls, cmul, determinant_and_cofactor,
                      gaussian_det, inertia_at_crossing, matrix_at, onsite_matrix, rational_n4_clock)


def evaluate(poly, x):
    value = 0
    for a in reversed(poly):
        value = value*x+a
    return value


def derivative(poly):
    return [i*c for i, c in enumerate(poly) if i]


def multiply_linear(poly, c):
    return [a-c*b for a, b in zip([0]+poly, poly+[0])]


def lagrange_basis(grid):
    for j, x in enumerate(grid):
        poly = [F(1)]
        den = 1
        for i, y in enumerate(grid):
            if i != j:
                poly = multiply_linear(poly, y)
                den *= x-y
        yield [c/den for c in poly]


def interpolate(grid, values):
    poly = [F(0)]*len(grid)
    for basis, y in zip(lagrange_basis(grid), values):
        poly = [c+d*y for c, d in zip(poly, basis)]
    assert [evaluate(poly, x) for x in grid] == values
    return poly


def symbol_polynomials(t, m):
    n = len(m)
    grid = list(range(-n, n+1))
    samples = [determinant_and_cofactor(matrix_at(t, m, x)) for x in grid]
    p = interpolate(grid, [a for a, _ in samples])
    c = interpolate(grid[1:-1], [b for _, b in samples[1:-1]])
    assert [evaluate(c, x) for x in grid] == [b for _, b in samples]
    for x in [F(-3, 2), F(5, 7)]:
        assert (evaluate(p, x), evaluate(c, x)) == determinant_and_cofactor(matrix_at(t, m, x))
    return p, c


def trim(poly):
    values = list(poly)
    while values and values[-1] == 0:
        values.pop()
    return values


def primitive(poly):
    """Scale a rational polynomial by a positive factor to primitive integers."""
    values = trim(poly)
    if not values:
        return []
    den = math.lcm(*(F(c).denominator for c in values))
    integers = [int(c*den) for c in values]
    div = math.gcd(*integers)
    return [a//div for a in integers]


def sturm_chain(poly):
    chain = [primitive(poly), primitive(derivative(poly))]
    while chain[-1]:
        rem = [F(a) for a in chain[-2]]
        divisor = chain[-1]
        while len(rem) >= len(divisor):
            k = len(rem)-len(divisor)
            v = rem[-1]/divisor[-1]
            for i, a in enumerate(divisor):
                rem[i+k] -= a*v
            rem = trim(rem)
        chain.append(primitive([-a for a in rem]))
    return chain[:-1]


def psign(p, x):
    """Sign of real rational polynomial with integer coefficients, at a/b."""
    numerator, den = x.numerator, x.denominator
    value, power = p[-1], 1
    for c in reversed(p[:-1]):
        power *= den
        value = value*numerator + c*power
    return (value > 0) - (value < 0)


def variations(signs):
    nonzero = [s for s in signs if s]
    return sum(x != y for x, y in zip(nonzero, nonzero[1:]))


def sturm_isolate(poly, bits=100):
    p = primitive(poly)
    chain = sturm_chain(p)
    assert len(chain[-1]) == 1, 'Secular polynomial has a multiple complex or real root.'
    limit = F(2+max((abs(c)//abs(p[-1]) for c in p[:-1]), default=0))
    var = lambda x: variations([psign(row, x) for row in chain])
    left, right = F(-limit), F(limit)
    assert psign(p, left) and psign(p, right)
    minus_inf = variations([((c[-1] > 0)-(c[-1] < 0))*(-1)**(len(c)-1) for c in chain])
    plus_inf = variations([((c[-1] > 0)-(c[-1] < 0)) for c in chain])
    assert var(left) == minus_inf and var(right) == plus_inf
    targets = [(left, right, minus_inf, plus_inf)]
    result = []
    while targets:
        a, b, va, vb = targets.pop()
        if va == vb:
            continue
        if va-vb == 1:
            sb = psign(p, b)
            if not sb:  # Sturm's half-open interval is (a,b].
                result.append((b, b))
                continue
            sa = psign(p, a)
            if not sa:
                sa = psign(chain[1], a)  # right-hand limit at simple left root
            assert sa*sb == -1
            while b-a > F(1, 2**bits):
                m = (a+b)/2
                sm = psign(p, m)
                if not sm:
                    a = b = m
                    break
                if sm == sa:
                    a = m
                else:
                    b = m
            result.append((a, b))
            continue
        m = (a+b)/2
        vm = var(m)
        targets.extend([(a, m, va, vm), (m, b, vm, vb)])
    assert len(result) == minus_inf-plus_inf
    return sorted(result), dict(degrees=[len(row)-1 for row in chain],
                                variations_at_minus_infinity=minus_inf,
                                variations_at_plus_infinity=plus_inf)


def times(a, b):
    products = [x*y for x in a for y in b]
    return min(products), max(products)


def interval_eval(coefficients, x):
    """Interval Horner for intervals of coefficients and an interval argument."""
    lo, hi = F(0), F(0)
    for amin, amax in reversed(coefficients):
        lo, hi = times((lo, hi), x)
        lo, hi = lo+amin, hi+amax
    return lo, hi


def quotient(a, b):
    assert b[0]*b[1] > 0, 'Cofactor sign unresolved. Increase isolation precision.'
    return times(a, (1/b[1], 1/b[0]))


def sqrt_lower(s, precision=30):
    scale = 10**precision
    return F(math.isqrt((s.numerator*scale**2)//s.denominator), scale)


def distances(zs, labels):
    records = []
    for i, j in combinations(range(len(zs)), 2):
        a, b = zs[i], zs[j]
        dist2 = (a[0]-b[0])**2+(a[1]-b[1])**2
        records.append((sqrt_lower(dist2)-a[2]-b[2], math.sqrt(float(dist2))+float(a[2]+b[2]),
                        labels[i], labels[j]))
    if not records:
        return None
    best = min(records, key=lambda r: r[0])
    return dict(lower_bound=str(best[0]), lower_decimal=float(best[0]), upper_decimal=min(r[1] for r in records),
                limiting_pair=[best[2], best[3]])


def summary_roots(boxes, pbox, cbox):
    """Bound slopes in the orthonormal code metric and unit-circle distances."""
    roots = []
    for chart, a, b in boxes:
        q = (a+b)/2
        z = ((1-q*q)/(1+q*q), 2*q/(1+q*q), b-a)
        dp = [(i*x, i*y) for i, (x, y) in enumerate(pbox) if i]
        cb = cbox
        if chart == 'cot':
            z = (-z[0], z[1], z[2])
            # Reversing all 2n+1 (or 2n-1) coefficients retains a k=pi root.
            dp = [(i*x, i*y) for i, (x, y) in enumerate(reversed(pbox)) if i]
            cb = list(reversed(cbox))
        top = interval_eval(dp, (a, b))
        bottom = interval_eval(cb, (a, b))
        if chart == 'cot':
            top = (-top[1], -top[0])
        v = quotient(top, (2*bottom[0], 2*bottom[1]))
        assert v[0]*v[1] > 0, 'Simple slope sign unresolved.'
        roots.append((math.atan2(float(z[1]), float(z[0])), z, v, chart, a, b))
    roots.sort(key=lambda r: r[0])
    disks = [r[1] for r in roots]
    pairs = list(combinations_with_replacement(range(len(roots)), 2))
    products = []
    for i, j in pairs:
        re, im = cmul(disks[i][:2], disks[j][:2])
        products.append((re, im, disks[i][2]+disks[j][2]))
    root_margin = distances(disks, list(range(len(roots))))
    pair_margin = distances(products, pairs)
    return dict(
        roots=[dict(k=k, chart=chart, bracket=[str(a), str(b)],
                    physical_slope_interval=[str(lo), str(hi)],
                    physical_slope_decimal=float((lo+hi)/2))
               for k, _, (lo, hi), chart, a, b in roots],
        minimum_abs_physical_slope_lower_decimal=float(min(
            (min(abs(v[0]), abs(v[1])) for _, _, v, *_ in roots), default=0)),
        root_chord=root_margin, pair_product_chord=pair_margin, unordered_pairs=len(pairs))


def add_band_inertias(result, t, m, onsite_error=F(0)):
    for root in result['roots']:
        a, b = map(F, root['bracket'])
        root['band_inertia'] = inertia_at_crossing(t, m, root['chart'], a, b, onsite_error)


def json_matrix(m):
    return [[list(map(str, z)) for z in row] for row in m]


def n4_input(data):
    n, mass = data['n'], F(data['mass'])
    assert n == 4 and mass > 0 and mass**2 > 3
    weights = rational_n4_clock()
    mu, eta = F(data['mu']), F(data['eta'])
    kl, kr = list(map(F, data['kappaL'])), list(map(F, data['kappaR']))
    m = onsite_matrix(weights, mu, eta, kl, kr)
    profiles = clock_controls(weights)
    assert profiles == tuple([F(x, 12) for x in row] for row in [[11, 8, 4, 1], [8, 4, 1], [1, 4, 8]])
    magnitudes2 = [mu**2, (mu+eta)**2, sum(x*x for x in kl), sum(x*x for x in kr)]
    quadratures = [abs(x) for x in [mu, mu+eta, *kl, *kr] if x]
    ratios = dict(weak_matrix_unit_magnitude_ratio=math.sqrt(float(max(magnitudes2)/min(z for z in magnitudes2 if z))),
                  weak_real_quadrature_magnitude_ratio=float(max(quadratures)/min(quadratures)))
    return n, mass, m, dict(controls=data, profiles=[[str(x) for x in row] for row in profiles], **ratios)


def calibration():
    prior = Path(__file__).resolve().parents[2]/'unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json'
    author = json.loads(prior.read_text())
    m = [[tuple(F(author['M'][part][i][j]) for part in ['real', 'imag'])
          for j in range(3)] for i in range(3)]
    assert m[0][0][0]+m[2][2][0] == 2*m[1][1][0]
    return 3, F(2), m, dict(calibration_source=str(prior.relative_to(prior.parents[3])),
                            expected_T=author['T'])


def certify(n, mass, m, meta):
    t = carrier_hopping(n, mass)
    det_t, im = gaussian_det([[(x, 0) for x in row] for row in t])
    assert im == 0 and det_t
    p, c = symbol_polynomials(t, m)
    real_boxes, sturm = sturm_isolate(p)
    boxes = [('tan', a, b) for a, b in real_boxes]
    finite_degree = len(trim(p))-1
    infinity_multiplicity = 2*n-finite_degree
    assert infinity_multiplicity <= 1, 'Multiple secular root at k=pi.'
    if infinity_multiplicity:
        boxes.append(('cot', F(0), F(0)))
    result = summary_roots(boxes, [(a, a) for a in p], [(a, a) for a in c])
    add_band_inertias(result, t, m)
    if 'expected_T' in meta:
        assert [[str(x) for x in row] for row in t] == meta.pop('expected_T')
        meta['previous_exact_T_reproduced'] = True
    return dict(n=n, mass=str(mass), physical_states=7, **meta,
                T=[[str(x) for x in row] for row in t], M=json_matrix(m),
                primitive_P_ascending=[str(x) for x in primitive(p)], detT=str(det_t),
                finite_polynomial_degree=finite_degree, k_pi_multiplicity=infinity_multiplicity,
                finite_nonreal_degree=finite_degree-len(real_boxes), simple_real_momenta=len(boxes),
                sturm=sturm, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument('input', type=Path, nargs='?')
    src.add_argument('--calibrate', action='store_true')
    parser.add_argument('-o', '--output', type=Path)
    args = parser.parse_args()
    fields = calibration() if args.calibrate else n4_input(json.loads(args.input.read_text(), parse_float=str))
    result = certify(*fields)
    text = json.dumps(result, indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
