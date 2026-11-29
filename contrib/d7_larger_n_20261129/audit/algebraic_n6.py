"""Two-chart certificate for the actual seven-state n=6 field and swap profiles."""
import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path

from algebraic_n5 import coefficient_enclosures, isolate_chart, residual_pair, round_out, strict_sign
from certify import add_band_inertias, summary_roots
from physical import carrier_hopping, inverse, onsite_matrix


def clock(bits):
    # s=sqrt(2), and the seven probabilities are affine in s.
    den = 2**bits
    lo = F(math.isqrt(2*den**2), den)
    hi = lo+F(1, den)
    assert lo*lo < 2 < hi*hi
    mid = (lo+hi)/2
    half = [(2-mid)/16, F(1, 8), (2+mid)/16]
    weights = half+[F(1, 4)]+half[::-1]
    assert sum(weights) == 1 and min(weights) > 0
    return weights, (lo, hi), (hi-lo)/32


def rounded_hopping(n, mass, bits):
    exact = carrier_hopping(n, mass)
    boxes = [[round_out((x, x), bits) for x in row] for row in exact]
    centre = [[(a+b)/2 for a, b in row] for row in boxes]
    err = [[(b-a)/2 for a, b in row] for row in boxes]
    error = max(sum(row) for rows in [err, list(zip(*err))] for row in rows)
    inv = inverse(centre)
    inverse_norm = max(sum(abs(v) for v in row) for row in inv)
    assert inverse_norm*error < 1
    return centre, error, inverse_norm*error


def certify(data, clock_bits=384, root_bits=80):
    n = data['n']
    assert n == 6
    mass, mu, eta = (F(data[key]) for key in ['mass', 'mu', 'eta'])
    kl, kr = list(map(F, data['kappaL'])), list(map(F, data['kappaR']))
    weights, rbox, weight_error = clock(clock_bits)
    assert mass > 0 and mass**2 > 2+rbox[1]
    t, terr, nonsingularity = rounded_hopping(n, mass, clock_bits)
    m = onsite_matrix(weights, mu, eta, kl, kr)
    onsite_error = 7*weight_error*(abs(eta)+2*sum(abs(v) for v in kl+kr))
    # For either chart the two Bloch phases have modulus one.
    total_error = onsite_error+2*terr
    p, c = coefficient_enclosures(t, m, total_error, clock_bits-32)
    assert strict_sign(p[-1]), 'Unresolved root at k=pi.'
    boxes, audit = [], {}
    for chart, coeff in [('tan', p), ('cot', p[::-1])]:
        chart_boxes, counts = isolate_chart(coeff, root_bits)
        boxes.extend((chart, a, b) for a, b in chart_boxes)
        audit[chart] = counts
    roots = summary_roots(boxes, p, c)
    add_band_inertias(roots, t, m, total_error)
    reciprocal = not kl[1] and not kr[1]
    if reciprocal and len(boxes) > 2:
        assert strict_sign(p[0]) and len(boxes) % 2 == 0
        roots['pair_product_chord'] = dict(lower_bound='0', lower_decimal=0., upper_bound='0', upper_decimal=0.,
                                           exact_collision='Opposite k roots have pair product 1.',
                                           colliding_pairs=[[i, len(boxes)-i-1] for i in range(len(boxes)//2)])
    if len(boxes) == 2*n-2:
        roots['residual_complex_pair'] = residual_pair(p, boxes)
    mags2 = [mu**2, (mu+eta)**2, sum(x*x for x in kl), sum(x*x for x in kr)]
    quadratures = [abs(x) for x in [mu, mu+eta, *kl, *kr] if x]
    return dict(controls=data, physical_states=7, clock_bits=clock_bits, root_bits=root_bits,
                sqrt2_bracket=[str(x) for x in rbox], T_dyadic_centre=[[str(x) for x in row] for row in t],
                T_centre_error_spectral_upper=str(terr), T_invertibility_neumann_factor=str(nonsingularity),
                onsite_centre_error_spectral_upper=str(onsite_error), total_centre_error_spectral_upper=str(total_error),
                P_coefficient_intervals=[[str(x) for x in v] for v in p],
                C_coefficient_intervals=[[str(x) for x in v] for v in c],
                finite_polynomial_degree=2*n, k_pi_multiplicity=0, finite_nonreal_degree=2*n-len(boxes),
                simple_real_momenta=len(boxes), reciprocal=bool(reciprocal), charts=audit, **roots,
                weak_matrix_unit_magnitude_ratio=math.sqrt(float(max(mags2)/min(x for x in mags2 if x))),
                weak_real_quadrature_magnitude_ratio=float(max(quadratures)/min(quadratures)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('-o', '--output', type=Path)
    parser.add_argument('--clock-bits', type=int, default=384)
    parser.add_argument('--root-bits', type=int, default=80)
    parser.add_argument('--kappaR-im', help='Replace the input imaginary RR exchange by this exact decimal.')
    args = parser.parse_args()
    data = json.loads(args.input.read_text(), parse_float=str)
    if args.kappaR_im is not None:
        data['kappaR'][1] = args.kappaR_im
    result = certify(data, args.clock_bits, args.root_bits)
    text = json.dumps(result, indent=2)+'\n'
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end='')


if __name__ == '__main__':
    main()
