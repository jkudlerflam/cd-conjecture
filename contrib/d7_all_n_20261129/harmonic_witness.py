"""Exact Fourier audit of the physical n=4 witness from the larger-cell team.

The eight roots are tested from uniform signs or harmonic dominance. All
determinant values are reconstructed using the companion-moment transfer.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from path_transfer import hopping_matrix, solve_rational


def cmul(x, y):
    return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def cdiv(x, y):
    denominator = y[0]*y[0] + y[1]*y[1]
    real, imag = cmul(x, (y[0], -y[1]))
    return real / denominator, imag / denominator


def determinant(matrix):
    work = [row.copy() for row in matrix]
    product = (F(1), F(0))
    for j in range(len(work)):
        pivot_row = next((i for i in range(j, len(work)) if work[i][j] != (0, 0)), None)
        if pivot_row is None:
            return F(0), F(0)
        if pivot_row != j:
            work[j], work[pivot_row] = work[pivot_row], work[j]
            product = -product[0], -product[1]
        pivot = work[j][j]
        product = cmul(product, pivot)
        for i in range(j+1, len(work)):
            factor = cdiv(work[i][j], pivot)
            for k in range(j+1, len(work)):
                real, imag = cmul(factor, work[j][k])
                work[i][k] = work[i][k][0] - real, work[i][k][1] - imag
    return product


def fourier_coefficients(transfer, onsite):
    """Interpolate det h = c0 + 2 Re(sum c_j z^j) on rational circle points."""
    n = len(transfer)
    cosine_rows, sine_rows, even_values, odd_values = [], [], [], []
    for index in range(n + 1):
        u = F(index, n + 1)
        x, y = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        powers = [(F(1), F(0))]
        for _ in range(n):
            powers.append(cmul(powers[-1], (x, y)))
        values = []
        for signed_y in (y, -y):
            matrix = [[(onsite[i][j][0] + x*(transfer[i][j] + transfer[j][i]),
                        onsite[i][j][1] + signed_y*(transfer[i][j] - transfer[j][i]))
                       for j in range(n)] for i in range(n)]
            real, imag = determinant(matrix)
            assert imag == 0
            values.append(real)
        cosine_rows.append([F(1), *(2*r for r, _ in powers[1:])])
        even_values.append((values[0]+values[1])/2)
        if index:
            sine_rows.append([-2*i for _, i in powers[1:]])
            odd_values.append((values[0]-values[1])/2)
    real = solve_rational(cosine_rows, even_values)
    imag = [F(0), *solve_rational(sine_rows, odd_values)]
    return list(zip(real, imag))


def physical_n4_onsite(controls):
    p = [F(1, 12), F(1, 4), F(1, 3), F(1, 4), F(1, 12)]
    mu, eta = F(controls['mu']), F(controls['eta'])
    left = tuple(F(controls[key]) for key in ('Re_kappaL', 'Im_kappaL'))
    right = tuple(F(controls[key]) for key in ('Re_kappaR', 'Im_kappaR'))
    onsite = [[(F(0), F(0)) for _ in range(4)] for _ in range(4)]
    for i in range(4):
        onsite[i][i] = mu + eta * sum(p[i+1:]), F(0)
    for i in range(3):
        real, imag = (sum(p[i+2:])*left[j] + sum(p[:i+1])*right[j] for j in (0, 1))
        onsite[i][i+1], onsite[i+1][i] = (real, imag), (real, -imag)
    return onsite


def modulus_upper(pair, precision=10**20):
    squared = sum(value*value for value in pair)
    if not squared:
        return F(0)
    scaled = squared * precision**2
    return F(isqrt(scaled.numerator // scaled.denominator) + 1, precision)


def samplings(ratios):
    """Uniform pi/4 grid with exact quadratic-field sign tests."""
    # Entries are (rational part, sqrt(2) coefficient) for each cos/sin.
    h = F(1, 2)
    cos_table = [(1,0),(0,h),(0,0),(0,-h),(-1,0),(0,-h),(0,0),(0,h)]
    sin_table = [cos_table[(j-2) % 8] for j in range(8)]
    def exact_sign(a, b):
        if a*b >= 0:
            return (a+b > 0) - (a+b < 0)
        square = a*a - 2*b*b
        return ((a>0)-(a<0))*((square>0)-(square<0))
    samples = []
    for j in range(8):
        value = [ratios[0][0], F(0)]
        for r, (real, imag) in enumerate(ratios[1:], 1):
            for i in range(2):
                value[i] += 2*(real*cos_table[(j*r) % 8][i] - imag*sin_table[(j*r) % 8][i])
        samples.append({'j': j, 'sign': exact_sign(*value),
                        'normalized_determinant_decimal': float(value[0])+2**.5*float(value[1])})
    return samples


def main():
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=directory/'inputs/n4_initial.json')
    parser.add_argument('--output', type=Path, default=directory/'n4_harmonics.json')
    args = parser.parse_args()
    source = json.loads(args.source.read_text())
    assert source['n'] == 4 and F(source['carrier_mass']) == 2
    transfer = hopping_matrix(4, 2)
    coeffs = fourier_coefficients(transfer, physical_n4_onsite(source['physical_controls']))
    det_t, zero = determinant([[(x, F(0)) for x in row] for row in transfer])
    assert zero == 0 and coeffs[4] == (det_t, 0) and det_t
    ratios = [(a/det_t, b/det_t) for a,b in coeffs]
    lower_harmonics = abs(ratios[0][0]) + 2*sum(modulus_upper(c) for c in ratios[1:4])
    samples = samplings(ratios)
    alternating = all(a['sign']*b['sign'] == -1 for a,b in zip(samples, samples[1:]+samples[:1]))
    assert alternating
    results = {'n': 4, 'mass': '2', 'weak_energy_unit': 'lambda^2 g^2 / 144',
               'source_sha256': sha256(args.source.read_bytes()).hexdigest(),
               'transfer_determinant': str(det_t),
               'coefficients_divided_by_det_T': [[str(a),str(b)] for a,b in ratios],
               'coefficients_divided_by_det_T_decimal': [[float(a),float(b)] for a,b in ratios],
               'lower_harmonic_sum_upper_bound_decimal': float(lower_harmonics),
               'leading_harmonic_amplitude_normalized': 2,
               'dominance_proved': lower_harmonics < 2,
               'uniform_grid_signs': samples,
               'eight_simple_roots_by_alternation_and_degree': alternating,
               'scope': 'Finite leading symbol at the supplied physical n=4 controls.'}
    args.output.write_text(json.dumps(results, indent=2)+'\n')
    print(json.dumps({key: results[key] for key in ('transfer_determinant',
        'coefficients_divided_by_det_T_decimal','lower_harmonic_sum_upper_bound_decimal',
        'dominance_proved','eight_simple_roots_by_alternation_and_degree')}, indent=2))


if __name__ == '__main__':
    main()
