"""Certify crossings and pair-sum separation at explicit equal-walk eight-state bonds.

Run from any directory with python-flint and SymPy. The printed JSON covers
the same inputs in rational, real/complex interval, and finite-field arithmetic.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat, fmpq_poly

from check_scalar import sufficient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d8_arbitrary_chirality_20261207"))
from modular import (I_MOD, PRIME, band_polynomial, fingerprint, physical_transfer,
                     symmetric_square)
from check_finite import transfer as grid_transfer


def continuants(length, mass):
    """Characteristic polynomials of the unit-hop path with a spectral shift."""
    diagonal = fmpq_poly([mass, 1])
    values = [fmpq_poly([1]), diagonal]
    for _ in range(2, length + 1):
        values.append(diagonal * values[-1] - values[-2])
    return values


def reflect(polynomial):
    return fmpq_poly([(-1)**k * c for k, c in enumerate(polynomial)])


def exact_transfer(n, penalty):
    """Rational residue pairing of the actual two unit-hop rails, with termination one."""
    length = n + 2
    normal = continuants(length, 4)
    express = continuants(length, 4 + penalty)
    terminated = express[-1] + express[-2]
    denominator = (terminated * normal[-1] - express[-2] * normal[-2])**2
    gcd, inverse, _ = reflect(denominator).xgcd(denominator)
    assert gcd == 1

    # First terms of 1 / [x^d denominator(1/x)], used in the residue at infinity.
    width = 2*n + 1
    degree = denominator.degree()
    coefficients = [fmpq(1)]
    for k in range(1, width):
        coefficients.append(-sum(denominator[degree-j] * coefficients[k-j]
                                 for j in range(1, k+1)))
    inverse_series = fmpq_poly(coefficients)

    left_rows, right_rows = [], []
    for i in range(n):
        left = normal[length-2-i]**2
        left_rows.extend(left[k] for k in range(width))
        numerator = reflect(terminated * normal[length-1-i])**2 * inverse % denominator
        reversed_terms = fmpq_poly([numerator[degree-1-k] for k in range(width)])
        right = reversed_terms.mul_low(inverse_series, width)
        right_rows.extend(right[k] for k in range(width))
    return -(fmpq_mat(n, width, left_rows) * fmpq_mat(n, width, right_rows).transpose())


def endpoint_index(transfer, field, sign):
    """Count negative pivots of the Hermitian endpoint by rigorous Schur complements."""
    n = transfer.nrows()
    matrix = acb_mat(sign * (transfer + transfer.transpose()))
    for i in range(n):
        matrix[i, i] += arb(field)
        if i + 1 < n:
            matrix[i, i+1] += acb(0, arb(field))
            matrix[i+1, i] -= acb(0, arb(field))
    negative = 0
    for j in range(n):
        diagonal = matrix[j, j]
        pivot = diagonal.real
        assert diagonal.imag.contains(0) and not pivot.contains(0)
        negative += int(pivot < 0)
        for i in range(j+1, n):
            factor = matrix[i, j].conjugate() / pivot
            for k in range(i, n):
                matrix[k, i] -= matrix[k, j] * factor
    return negative


def certify(n, penalty):
    transfer = exact_transfer(n, penalty)
    reduced = physical_transfer(n, penalty, 1, 1, PRIME)
    for i in range(n):
        for j in range(n):
            v = transfer[i, j]
            assert int(v.p) * pow(int(v.q), -1, PRIME) % PRIME == reduced[i, j]

    exponent = 3*(n+2)
    field = fmpq(1, penalty**exponent)
    endpoints = [endpoint_index(transfer, field, sign) for sign in (1, -1)]
    field_mod = pow(penalty, -exponent, PRIME)
    determinant = band_polynomial(reduced, field_mod, field_mod, PRIME)
    products = symmetric_square(determinant)
    assert products.gcd(products.derivative()).is_one()
    assert sufficient(n+2, penalty, Fraction(1))
    return dict(n=n, D=penalty, field_denominator_exponent=exponent,
                negative_indices_at_zero_and_pi=endpoints,
                minimum_right_movers=abs(endpoints[0]-endpoints[1]),
                minimum_left_movers=abs(endpoints[0]-endpoints[1]),
                band_degree=determinant.degree(), product_degree=products.degree(),
                product_gcd_degree=0, band_sha256=fingerprint(determinant),
                product_sha256=fingerprint(products), scalar_wall_inequality_passed=True)


if __name__ == "__main__":
    ctx.prec = 2048
    assert I_MOD**2 % PRIME == PRIME-1
    for n in (2, 3, 4, 5):
        assert exact_transfer(n, 64) == grid_transfer(n, 64, walk=fmpq(1), termination=1)
    result = dict(mass=4, both_walks=1, termination=1, field_rule="u=chi=D^(-3(n+2))",
                  arb_bits=ctx.prec, reduction_prime=PRIME, imaginary_unit_mod_prime=I_MOD,
                  exact_two_carrier_grid_checks=[2, 3, 4, 5],
                  certificates=[certify(n, d) for n, d in
                                ((28, 1024), (32, 4096), (36, 4096), (40, 4096))])
    print(json.dumps(result, indent=2))
