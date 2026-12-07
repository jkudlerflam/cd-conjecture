"""Exact modular certificates for the finite eight-state wall transfer.

Requires python-flint. Optional --check-grid compares small sizes with the
original rational two-carrier solve, which also imports SymPy.
"""

import argparse
import hashlib
import json
import sys
from math import isqrt
from pathlib import Path

from flint import nmod_mat, nmod_poly


PRIME = 998244353
I_MOD = 911660635
HERE = Path(__file__).resolve().parent


def continuants(size, mass, hop, prime):
    """Principal determinants of s + mass - hop Adj(P_k), k=0,...,size."""
    linear = nmod_poly([mass, 1], prime)
    values = [nmod_poly([1], prime), linear]
    for _ in range(2, size + 1):
        values.append(linear * values[-1] - (hop * hop % prime) * values[-2])
    return values


def negate_argument(polynomial):
    return nmod_poly([(-1 if j % 2 else 1) * c
                      for j, c in enumerate(polynomial.coeffs())], polynomial.modulus())


def physical_transfer(n, D, walk, termination, prime):
    """Compute -Gram of the two squared-resolvent filters by modular residues."""
    m = n + 2
    low = continuants(m, 4, walk, prime)
    high = continuants(m, 4 + D, 1, prime)
    express = high[m] + termination * high[m-1]
    q = express * low[m] - high[m-1] * low[m-1]
    q2 = q * q
    reflected_q2 = negate_argument(q2)
    gcd, inverse, _ = reflected_q2.xgcd(q2)
    if not gcd.is_one():
        raise ArithmeticError("Singular pair resolvent at this prime and rail")
    assert (reflected_q2 * inverse) % q2 == 1
    # Expand B(s)/q(s)^2 at infinity. Pairing these coefficients with A(s)
    # gives the sum of residues of A(s)B(s)/q(s)^2 at its finite poles.
    width = 2 * (m - 2) + 1
    reversed_inverse = q2.reverse().inverse_series_trunc(width)
    left_rows, right_rows = [], []
    for i in range(n):
        r = i + 1
        left = pow(walk, 2*r, prime) * low[m-1-r]**2
        left_rows.extend(int(left[k]) for k in range(width))
        raw_right = pow(walk, i, prime) * express * low[m-1-i]
        residue_numerator = (negate_argument(raw_right)**2 * inverse) % q2
        series = residue_numerator.reverse(q2.degree()-1).mul_low(reversed_inverse, width)
        right_rows.extend(int(series[k]) for k in range(width))
    left = nmod_mat(n, width, left_rows, prime)
    right = nmod_mat(n, width, right_rows, prime)
    return -(left * right.transpose())


def band_polynomial(transfer, field, exchange, prime):
    """Interpolate the cleared, unnormalized determinant at 2n+1 points."""
    n = transfer.nrows()
    onsite = nmod_mat(n, n, prime)
    for j in range(n):
        onsite[j, j] = field
        if j + 1 < n:
            onsite[j, j+1] = I_MOD * exchange
            onsite[j+1, j] = -I_MOD * exchange
    t_transpose = transfer.transpose()

    def evaluate(z):
        return int((z*z*transfer + z*onsite + t_transpose).det())

    degree = 2*n
    differences = [evaluate(z) for z in range(degree+1)]
    polynomial = nmod_poly([], prime)
    basis = nmod_poly([1], prime)
    for j in range(degree+1):
        polynomial += differences[0] * basis
        differences = [(b-a) % prime for a, b in zip(differences, differences[1:])]
        basis *= nmod_poly([-j, 1], prime) * pow(j+1, -1, prime)
    assert polynomial.degree() == degree
    assert polynomial[0] == polynomial[degree] == transfer.det()
    assert all(polynomial(z) == evaluate(z) for z in (degree+1, degree+7))
    return polynomial


def series_exp(polynomial, precision):
    """Formal exponential of a series with zero constant, by Newton doubling."""
    value = nmod_poly([1], polynomial.modulus())
    length = 1
    while length < precision:
        length = min(2*length, precision)
        derivative = value.derivative().mul_low(value.inverse_series_trunc(length), length-1)
        correction = 1 + polynomial.truncate(length) - derivative.integral()
        value = value.mul_low(correction, length)
    return value


def symmetric_square(polynomial):
    """Monic polynomial of unordered root products, including squares."""
    degree = polynomial.degree()
    count = degree * (degree+1) // 2
    prime = polynomial.modulus()
    if count >= prime:
        raise ValueError("Pair-product count must be less than the prime")
    reverse = polynomial.reverse()
    # -x reverse'/reverse sums the nonconstant root power sums.
    powers = (-reverse.derivative()).mul_low(reverse.inverse_series_trunc(2*count), 2*count)
    half = pow(2, -1, prime)
    negative_traces = [-(int(powers[k-1])**2 + int(powers[2*k-1])) * half % prime
                       for k in range(1, count+1)]
    logarithm = nmod_poly(negative_traces, prime).integral()
    result = series_exp(logarithm, count+1).reverse(count)
    assert result.degree() == count and result[0] != 0
    return result


def fingerprint(polynomial):
    """SHA-256 of four unsigned little-endian bytes per ascending coefficient."""
    data = b"".join(int(c).to_bytes(4, "little") for c in polynomial.coeffs())
    return hashlib.sha256(data).hexdigest()


def check_companion_square(polynomial):
    """Compare the trace algorithm to the literal action on quadratic monomials."""
    from itertools import combinations_with_replacement

    d = polynomial.degree()
    p = polynomial.modulus()
    scale = pow(int(polynomial[d]), -1, p)
    columns = [[(j+1, 1)] for j in range(d-1)]
    columns.append([(j, -int(polynomial[j])*scale % p) for j in range(d)])
    pairs = list(combinations_with_replacement(range(d), 2))
    index = {pair: i for i, pair in enumerate(pairs)}
    action = nmod_mat(len(pairs), len(pairs), p)
    for j, (a, b) in enumerate(pairs):
        for r, x in columns[a]:
            for s, y in columns[b]:
                row = index[min(r,s), max(r,s)]
                action[row, j] = int(action[row, j]) + x*y
    assert action.charpoly() == symmetric_square(polynomial)


def check_grid():
    """Independent small-n rational solve of the complete two-carrier graph."""
    from flint import fmpq
    sys.path.insert(0, str(HERE.parent / "d8_wall_band_20261204"))
    from check_finite import transfer

    cases = [(n, V) for n in (1, 2, 3, 4) for V in (0, 1)]
    prime = PRIME
    for n, V in cases:
        exact = transfer(n, 4096, walk=fmpq(1, 2), termination=V)
        modular = physical_transfer(n, 4096, pow(2, -1, prime), V, prime)
        for i in range(n):
            for j in range(n):
                v = exact[i, j]
                reduced = int(v.p) * pow(int(v.q), -1, prime) % prime
                assert modular[i, j] == reduced
        if V == 1:
            check_companion_square(band_polynomial(modular, 1, 1, prime))
        if n >= 2:
            reciprocal = band_polynomial(modular, 1, 0, prime)
            pairs = symmetric_square(reciprocal)
            assert pairs.gcd(pairs.derivative()).degree() > 0
    return cases


def certify(n, D=4096, field_exponent=None):
    prime = PRIME
    assert all(prime % d for d in range(2, isqrt(prime)+1))
    assert I_MOD**2 % prime == prime-1
    walk = pow(2, -1, prime)
    transfer = physical_transfer(n, D, walk, 1, prime)
    field = 1
    parameters = {}
    if field_exponent is not None:
        # For these physical rails the positive return filters give T00 < 0.
        scale = -int(transfer[0, 0]) % prime
        field = scale * pow(10, -field_exponent, prime) % prime
        parameters = dict(D=str(D), field_exponent=field_exponent,
                          abs_T00_mod_p=scale, equal_u_chi_mod_p=field)
    determinant = band_polynomial(transfer, field, field, prime)
    pairs = symmetric_square(determinant)
    gcd = pairs.gcd(pairs.derivative())
    assert gcd.is_one()
    return dict(n=n, **parameters, band_degree=determinant.degree(), det_transfer=int(transfer.det()),
                pair_degree=pairs.degree(), pair_gcd_degree=gcd.degree(),
                band_sha256=fingerprint(determinant), pair_sha256=fingerprint(pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=[32, 70, 100, 128])
    parser.add_argument("--check-grid", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    document = dict(prime=PRIME, imaginary=I_MOD, mass=4, D=4096, termination=1,
                    walk="1/2", u=1, chi=1)
    if args.check_grid:
        document["rational_grid_matches_n_V"] = check_grid()
    document["certificates"] = [certify(n) for n in args.sizes]
    document["interval_witnesses"] = dict(
        field_rule="u=chi=10^(-field_exponent) |T00|",
        certificates=[certify(n, 4**(n+4), e) for n,e in ((18, 72), (32, 120))])
    data = json.dumps(document, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    print(data, end="")
