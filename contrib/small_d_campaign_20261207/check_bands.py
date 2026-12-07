"""Certify finite eight-state bands with smaller D using the physical rational transfer."""
import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d8_wall_band_20261204" / "chirality"))
from certify_chiral import (acb, acb_mat, arb, chart, ctx, determinant_polynomial,
                           fmpq, lower_decimal, matrix_at, projected_field,
                           real_roots, real_value, sign, transfer)
from check_scalar import sufficient


def certify_case(n, penalty, walk, field, exchange, expected, root_bits):
    assert sufficient(n + 2, penalty, Fraction(walk))
    nwords = projected_field(n)
    t = transfer(n, penalty, mass=4, walk=fmpq(walk), termination=1)
    scale = abs(t[0, 0])
    normalized = acb_mat(t / scale)
    onsite = acb_mat(n, n)
    for i in range(n):
        onsite[i, i] = arb(field)
        if i + 1 < n:
            onsite[i, i+1] = acb(0, arb(exchange))
            onsite[i+1, i] = -onsite[i, i+1]
    axis, phase, matrices, zero, infinity = chart(onsite, normalized)
    polynomial = determinant_polynomial(matrices, zero, infinity)
    roots, cover = real_roots(polynomial, root_bits)
    assert len(roots) == expected and sign(infinity)
    derivative = polynomial.derivative()
    slopes, phases = [], []
    for q in roots:
        # matrix_at is the Hermitian phase pencil multiplied by 1+q^2.
        cofactor = (-1)**(n-1) * real_value(matrix_at(matrices, q).charpoly()[1])
        assert sign(cofactor)
        v = derivative(q) / (2 * cofactor)
        assert sign(v)
        slopes.append(v)
        phases.append(phase * acb(1 - q*q, 2*q) / (1 + q*q))
    pairs = [a*b for a, b in combinations_with_replacement(phases, 2)]
    gap = min(abs(a-b).lower() for a, b in combinations(pairs, 2))
    assert gap > 0 and sum(v > 0 for v in slopes) * 2 == expected
    slow = min(abs(v).lower() for v in slopes)
    return dict(n=n, D=penalty, walk=walk, mass=4, termination=1,
                weak_field_over_abs_T00=str(field), imaginary_exchange_over_abs_T00=str(exchange),
                exact_word_projection_size=nwords, abs_T00_ball=arb(scale).str(15),
                root_bits=root_bits, chart_axis=axis, polynomial_degree=polynomial.degree(),
                cover=cover, simple_fermi_points=len(roots), positive_velocities=expected//2,
                unordered_pair_sums=len(pairs), pair_comparisons=comb(len(pairs), 2),
                minimum_pair_chord_lower=lower_decimal(gap),
                smallest_abs_slope_over_abs_T00_lower=lower_decimal(slow),
                smallest_abs_slope_in_lambda2g2_lower=lower_decimal(slow * arb(scale)),
                scalar_spacing_inequality=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=2048)
    parser.add_argument("--root-bits", type=int, default=512)
    args = parser.parse_args()
    ctx.prec = args.bits
    cases = [
        (11, 64, "1", 17, 10),
        (11, 4096, "1", 23, 14),
        (11, 16384, "1/2", 42, 18),
    ]
    checked = []
    for n, penalty, walk, exponent, expected in cases:
        weak = fmpq(1, 10**exponent)
        checked.append(certify_case(n, penalty, walk, weak, weak, expected, args.root_bits))
    print(json.dumps(dict(working_bits=ctx.prec, cases=checked), indent=2))


if __name__ == "__main__":
    main()
