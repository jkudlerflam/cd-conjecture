"""Certify the original unbiased W-clock leading symbol for exact decimal controls.

Usage: python certify.py INPUT.json [--output OUTPUT.json] [--bits 768]
Requires python-flint. Root counts use Bernstein subdivision and Descartes'
rule of signs. Every decision that proves a strict inequality uses an Arb ball.
"""
import argparse
from decimal import Decimal
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path

import flint
from flint import acb, acb_mat, arb, arb_mat, arb_poly, ctx, fmpq


def literal(s):
    if not isinstance(s, str):
        raise ValueError("supply each exact decimal control as a JSON string")
    numerator, denominator = Decimal(s).as_integer_ratio()
    return arb(fmpq(numerator, denominator))


def sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def real_value(z):
    if not z.imag.contains(0):
        raise ArithmeticError("Hermitian determinant has inconsistent imaginary enclosure")
    return z.real


def hopping(n, mass):
    width = n + 1
    size = width**2
    matrix_type = acb_mat if isinstance(mass, acb) else arb_mat
    grid = matrix_type(size, size)
    for p in range(width):
        for q in range(width):
            i = p * width + q
            grid[i, i] = 2 * mass
            if p + 1 < width:
                grid[i, i + width] = grid[i + width, i] = -1
            if q + 1 < width:
                grid[i, i + 1] = grid[i + 1, i] = -1
    source = matrix_type(size, 1)
    source[n * width, 0] = 1
    response = grid.solve(source, algorithm="lu")
    left, right = matrix_type(n, size), matrix_type(size, n)
    for p in range(width):
        for q in range(width):
            i = p * width + q
            if p < n:
                left[p, i] = response[i, 0]
            if q < n:
                right[i, q] = response[i, 0]
    return -2 * (left * grid.solve(right, algorithm="lu"))


def physical_matrices(data):
    n = data["n"]
    mass, mu, eta = (literal(data[key]) for key in ("mass", "mu", "eta"))
    left_swap, right_swap = (acb(*map(literal, data[key])) for key in ("kappaL", "kappaR"))
    angle = arb.pi() / (n + 2)
    if not mass > 2 * angle.cos():
        raise ValueError("a strictly positive single-charge gap is required")
    weights = [2 * ((j + 1) * angle).sin()**2 / (n + 2) for j in range(n + 1)]
    onsite = acb_mat(n, n)
    for i in range(n):
        onsite[i, i] = mu + eta * sum(weights[i + 1:])
        if i + 1 < n:
            entry = left_swap * sum(weights[i + 2:]) + right_swap * sum(weights[:i + 1])
            onsite[i, i + 1] = entry
            onsite[i + 1, i] = entry.conjugate()
    return onsite, acb_mat(hopping(n, mass))


def chart(onsite, transfer):
    """Choose a rational rotation with both half-circle endpoints certified regular."""
    # Cayley parameters 0,1,2,... give distinct axes modulo antipodes.
    # A nonzero degree-2n Bloch polynomial has at most 2n distinct unit roots.
    n = onsite.nrows()
    for j in range(2 * n + 2):
        t = arb(j)
        phase = acb(1 - t*t, 2*t) / (1 + t*t)
        right = phase * transfer
        left = phase.conjugate() * transfer.transpose()
        constant = onsite + right + left
        linear = acb(0, 2) * (right - left)
        leading = onsite - right - left
        at_zero = real_value(constant.det())
        at_infinity = real_value(leading.det())
        if sign(at_zero) and sign(at_infinity):
            return j, phase, (constant, linear, leading), at_zero, at_infinity
    raise ArithmeticError("no regular chart axis certified; increase working precision")


def matrix_at(matrices, q):
    constant, linear, leading = matrices
    return constant + q * (linear + q * leading)


def determinant_polynomial(matrices, at_zero, at_infinity):
    n = matrices[0].nrows()
    nodes = [arb(j - n) / (1 << (n - 1).bit_length()) for j in range(2 * n + 1)]
    values = [real_value(matrix_at(matrices, q).det()) for q in nodes]
    poly = arb_poly.interpolate(nodes, values, algorithm="newton")
    coefficients = poly.coeffs()
    if len(coefficients) != 2 * n + 1:
        raise ArithmeticError("determinant degree unresolved")
    # Both computations enclose the same exact coefficients. The direct endpoint
    # determinants avoid interpolation cancellation at these two coefficients.
    coefficients[0] = coefficients[0].intersection(at_zero)
    coefficients[-1] = coefficients[-1].intersection(at_infinity)
    return arb_poly(coefficients)


def bernstein_split(coefficients, t):
    """Exact de Casteljau restriction, evaluated with outward rounding."""
    level = coefficients
    left, right = [level[0]], [level[-1]]
    while len(level) > 1:
        level = [(1 - t) * a + t * b for a, b in zip(level, level[1:])]
        left.append(level[0])
        right.append(level[-1])
    return left, right[::-1]


def split_fractions(degree):
    # More distinct possible split points than roots, useful for exact zeros
    # at a midpoint. All cuts are dyadic and lie in the middle half.
    steps = 1 << (degree + 1).bit_length()
    return [arb(1) / 2] + [
        (arb(1) / 2 + direction * arb(j) / (4 * steps))
        for j in range(1, steps + 1) for direction in (-1, 1)
    ]


def project(t, orientation):
    return orientation * t / (1 - t)


def refine(poly, lo, hi, orientation, left_sign, right_sign, fractions, root_bits):
    """Refine a cell already known to contain exactly one real root."""
    tolerance = arb((1, -root_bits))
    if left_sign * right_sign != -1:
        raise ArithmeticError("one-variation cell lacks a certified sign change")
    for _ in range(ctx.prec):
        if hi < 1:
            a, b = project(lo, orientation), project(hi, orientation)
            if abs(b - a) < tolerance * (1 + abs(a)):
                return a.union(b)
        for fraction in fractions:
            trial = lo + fraction * (hi - lo)
            trial_sign = sign(poly(project(trial, orientation)))
            if trial_sign:
                break
        else:
            raise ArithmeticError("real bracket unresolved; increase working precision")
        if trial_sign == left_sign:
            lo = trial
        else:
            hi = trial
    raise ArithmeticError("real bracket too wide; increase working precision")


def real_roots(poly, root_bits):
    """Cover both real half-lines, including neighborhoods of projective infinity."""
    degree = poly.degree()
    fractions = split_fractions(degree)
    roots = []
    cells = {"discarded_zero_variations": 0, "isolated_one_variation": 0, "subdivisions": 0}
    for orientation in (-1, 1):
        # q = orientation*t/(1-t), 0<=t<=1. After clearing (1-t)^degree,
        # the Bernstein coefficients are the signed power coefficients / binomial.
        coefficients = [poly[j] * orientation**j / comb(degree, j) for j in range(degree + 1)]
        queue = [(arb(0), arb(1), coefficients, 0)]
        while queue:
            lo, hi, values, depth = queue.pop()
            signs = [sign(v) for v in values if not v.is_zero()]
            if 0 not in signs:
                variations = sum(a != b for a, b in zip(signs, signs[1:]))
                if variations == 0:
                    cells["discarded_zero_variations"] += 1
                    continue
                if variations == 1:
                    roots.append(refine(poly, lo, hi, orientation, signs[0], signs[-1],
                                        fractions, root_bits))
                    cells["isolated_one_variation"] += 1
                    continue
            if depth > ctx.prec:
                raise ArithmeticError("root multiplicity or variation unresolved")
            for fraction in fractions:
                left, right = bernstein_split(values, fraction)
                if sign(left[-1]):
                    break
            else:
                raise ArithmeticError("subdivision endpoint unresolved; increase precision")
            mid = lo + fraction * (hi - lo)
            queue.extend([(lo, mid, left, depth + 1), (mid, hi, right, depth + 1)])
            cells["subdivisions"] += 1
    roots.sort(key=lambda q: q.mid().fmpq())
    if any(not a < b for a, b in zip(roots, roots[1:])):
        raise ArithmeticError("root intervals overlap; increase bracket precision")
    return roots, cells


def lower_decimal(x):
    """A decimal lower bound with directed rounding; x is nonnegative."""
    if x <= 0:
        return "0"
    mid, radius, exponent = (int(i) for i in x.mid_rad_10exp(15))
    return str(Decimal(f"{max(0, mid - radius)}e{exponent}").normalize())


def certify(data, root_bits=144):
    onsite, transfer = physical_matrices(data)
    axis, phase, matrices, at_zero, at_infinity = chart(onsite, transfer)
    poly = determinant_polynomial(matrices, at_zero, at_infinity)
    roots, coverage = real_roots(poly, root_bits)
    derivative = poly.derivative()
    n = data["n"]
    points, phases, speeds, directions = [], [], [], []
    for q in roots:
        cofactor = (-1)**(n - 1) * real_value(matrix_at(matrices, q).charpoly()[1])
        if not sign(cofactor):
            raise ArithmeticError("spectral cofactor unresolved; increase bracket precision")
        velocity = derivative(q) / (2 * cofactor)
        if not sign(velocity):
            raise ArithmeticError("crossing velocity unresolved; increase precision")
        z = phase * acb(1 - q*q, 2*q) / (1 + q*q)
        phases.append(z)
        speeds.append(abs(velocity).lower())
        directions.append(sign(velocity))
        points.append({"q": q.str(25), "k_cell": (phase.arg() + 2*q.atan()).str(25),
                       "dE_dk_cell": velocity.str(20)})
    positive = directions.count(1)
    negative = directions.count(-1)
    if positive != negative:
        raise ArithmeticError("unequal left/right counts on a periodic Hermitian symbol")
    indices = list(combinations_with_replacement(range(len(phases)), 2))
    products = [phases[a] * phases[b] for a, b in indices]
    unresolved = 0
    min_chord = None
    for a, b in combinations(range(len(products)), 2):
        bound = abs(products[a] - products[b]).lower()
        if not bound > 0:
            unresolved += 1
        if min_chord is None or bound < min_chord:
            min_chord = bound
    return {
        "physical_inputs": data, "working_precision_bits": ctx.prec,
        "root_precision_bits": root_bits, "python_flint_version": flint.__version__,
        "chart_axis_cayley_parameter": axis, "determinant_degree": poly.degree(),
        "det_at_chart_zero": at_zero.str(15), "det_at_projective_infinity": at_infinity.str(15),
        "descartes_cover": coverage, "real_fermi_points": len(roots),
        "right_movers": positive, "left_movers": negative,
        "minimum_abs_cell_velocity_lower_bound": lower_decimal(min(speeds)) if speeds else None,
        "unordered_pair_sums_including_doubles": len(products),
        "pair_sum_comparisons": comb(len(products), 2), "unresolved_pair_comparisons": unresolved,
        "all_pair_sums_distinct": unresolved == 0 if products else None,
        "minimum_pair_sum_chord_lower_bound": lower_decimal(min_chord) if min_chord is not None else None,
        "points_in_increasing_chart_momentum": points,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--bits", type=int, default=768)
    parser.add_argument("--root-bits", type=int, default=144)
    args = parser.parse_args()
    if not 24 <= args.root_bits < args.bits - 32:
        parser.error("require 24 <= root-bits < bits-32")
    ctx.prec = args.bits
    result = certify(json.loads(args.input.read_text()), args.root_bits)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
