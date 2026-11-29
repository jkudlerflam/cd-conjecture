"""Fifth-harmonic certificate at the two physical n=6 five-pair points.

Round the exact companion hopping and algebraic profiles to dyadic rationals.
A uniform determinant error bounds every Fourier coefficient of the original.
"""
from fractions import Fraction as F
import hashlib
import json
from math import ceil, factorial, isqrt
from pathlib import Path

from harmonic_witness import fourier_coefficients, modulus_upper
from path_transfer import hopping_matrix


def certify(path, bits=256):
    data = json.loads(path.read_text())
    n = data['n']
    assert n == 6
    mass, mu, eta = (F(data[k]) for k in ('mass','mu','eta'))
    left, right = tuple(map(F,data['kappaL'])), tuple(map(F,data['kappaR']))
    grid = 2**bits
    root = F(isqrt(2*grid**2),grid)
    assert root**2 < 2 < (root+F(1,grid))**2

    def dyadic(x):
        scaled = x*grid
        return F(scaled.numerator//scaled.denominator,grid)

    exact_transfer = hopping_matrix(n, mass, 1)
    transfer = [[dyadic(x) for x in row] for row in exact_transfer]
    weights = [(2-root)/16,F(1,8),(2+root)/16,F(1,4),(2+root)/16,F(1,8),(2-root)/16]
    onsite = [[(F(0),F(0)) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        onsite[i][i] = dyadic(mu+eta*sum(weights[i+1:])), F(0)
        if i < n-1:
            ell, r = sum(weights[i+2:]), sum(weights[:i+1])
            re, im = (dyadic(left[j]*ell+right[j]*r) for j in range(2))
            onsite[i][i+1], onsite[i+1][i] = (re,im), (re,-im)
    entry_error = (4+abs(eta)+sum(map(abs,left+right)))/grid
    magnitude = entry_error + max(abs(transfer[i][j])+abs(transfer[j][i])
                                  + sum(map(abs,onsite[i][j])) for i in range(n) for j in range(n))
    error = factorial(n)*n*entry_error*magnitude**(n-1)
    coefficients = fourier_coefficients(transfer, onsite)
    precision = grid**2
    upper = [modulus_upper(pair,precision)+error for pair in coefficients]
    lower5 = upper[5] - 2*error - F(1,precision)
    assert lower5 > 0
    amplitude = (upper[0]+2*sum(upper[j] for j in range(1,n+1) if j!=5))/(2*lower5)
    derivative = sum(j*upper[j] for j in range(1,n+1) if j!=5)/(5*lower5)
    return {'source':path.name, 'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'mass':str(mass), 'dyadic_bits':bits,
            'max_Fourier_coefficient_error_upper_decimal':float(error),
            'absolute_fifth_coefficient_lower_decimal':float(lower5),
            'sum_of_other_amplitudes_over_fifth_upper_decimal':float(amplitude),
            'sum_of_other_derivatives_over_fifth_derivative_upper_decimal':float(derivative),
            'outward_amplitude_bound_thousandths':ceil(1000*amplitude),
            'outward_derivative_bound_thousandths':ceil(1000*derivative),
            'strict_fifth_harmonic_dominance':amplitude<1,
            'exactly_ten_simple_roots_by_C1_bound':amplitude**2+derivative**2<1}


def main():
    sources=Path(__file__).resolve().parent.parent/'d7_larger_n_20261129'/'audit'
    checks=[certify(sources/name) for name in ('input_n6_chiral.json','input_n6_high_mass.json')]
    assert all(case['exactly_ten_simple_roots_by_C1_bound'] for case in checks)
    print(json.dumps(checks,indent=2))


if __name__=='__main__':
    main()
