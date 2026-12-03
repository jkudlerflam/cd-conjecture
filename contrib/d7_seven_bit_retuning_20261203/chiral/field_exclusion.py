"""Exclude twelve unit roots for arbitrary data fields and imaginary swaps at mass two."""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
import json
from math import comb, isqrt
from pathlib import Path
import sys

from flint import acb, ctx

from imaginary_sector import N, SCALE, field_terms, rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certificate"))
from certify import physical_matrices


def physical_check(terms):
    """Compare the expanded polynomial with the independent two-carrier grid."""
    samples = [(0, 0, 0, 0), (1, -3, 9, 5), (64, -35, -63, 23), (-5, 7, 4, -9)]
    ws = [Fraction(2), Fraction(-5, 4), Fraction(5, 8)]

    def literal(value):
        q = Fraction(value) / SCALE
        return str(Decimal(q.numerator) / Decimal(q.denominator))

    for integers in samples:
        u, v, b, a = (Fraction(t, 8) for t in integers)
        inputs = {"n": N, "mass": "2", "mu": literal(b), "eta": literal(a-b),
                  "kappaL": ["0", literal(u)], "kappaR": ["0", literal(v)]}
        onsite, hopping = physical_matrices(inputs)
        ib, ia = acb(0, -rational(b)), acb(0, -rational(a))
        for test in ws:
            w = rational(test)
            physical = SCALE * (acb(0, -1) * onsite + w * hopping - hopping.transpose() / w)
            expanded = sum(co * w**l * rational(u)**j * rational(v)**k * ib**s * ia**f
                           for (l, j, k, s, f), co in terms.items())
            if not expanded.overlaps(physical.det()):
                raise ArithmeticError("expanded coefficients disagree with physical determinant")
    return len(samples) * len(ws)


def projected(terms, chart):
    coefficients = {l: {} for l in range(1, N + 1)}
    for (l, j, k, s, f), value in terms.items():
        if l < 1:
            continue
        power = [j, k, s, f]
        if chart >= 0:
            # The chart's dominant coordinate equals +1. Its slot now holds h=1/U.
            power[chart] = N - l - sum(power)
        phase = s + f
        key = (*power, phase % 2)
        coefficients[l][key] = coefficients[l].get(key, 0) + (-1)**((phase+1)//2) * value
    return coefficients



COEFFICIENT_BITS = 256


def integer_endpoints(coefficient):
    """Outward dyadic rounding on the common coefficient scale."""
    scale = 1 << COEFFICIENT_BITS
    low, high = (coefficient.lower().fmpq() * scale, coefficient.upper().fmpq() * scale)
    return int(low.floor()), int(high.ceil())


@lru_cache(maxsize=65536)
def interval_powers_numerator(lo, hi, bits):
    """Exact monomial range with denominator 2^(bits*degree) understood."""
    scale = 1 << bits
    left = lo.numerator * (scale // lo.denominator)
    right = hi.numerator * (scale // hi.denominator)
    result = [(1, 1)]
    for degree in range(1, N + 1):
        a, b = left**degree, right**degree
        low = 0 if degree % 2 == 0 and left <= 0 <= right else min(a, b)
        result.append((low, max(a, b)))
    return result


def multiply_ends(a, b, c, d):
    if a >= 0:
        if c >= 0:
            return a*c, b*d
        if d <= 0:
            return b*c, a*d
        return b*c, b*d
    if b <= 0:
        if c >= 0:
            return a*d, b*c
        if d <= 0:
            return b*d, a*c
        return a*d, a*c
    if c >= 0:
        return a*d, b*d
    if d <= 0:
        return b*c, a*c
    return min(a*d, b*c), max(a*c, b*d)


def integer_table(terms, chart):
    output = {}
    for l, table in projected(terms, chart).items():
        rows = []
        for key, value in table.items():
            exponents, imaginary = key[:4], key[4]
            indices = tuple((axis, d) for axis, d in enumerate(exponents) if d)
            rows.append((indices, N-l-sum(exponents), imaginary, *integer_endpoints(value)))
        output[l] = rows
    return output


def norm_squared(table, ranges, bits):
    """Integer enclosures on the denominator 2^[2*(256+bits*(7-l))]."""
    lower, upper = [0, 0], [0, 0]
    for indices, remainder, component, lo, hi in table:
        for axis, exponent in indices:
            l, h = ranges[axis][exponent]
            lo, hi = multiply_ends(lo, hi, l, h)
        lower[component] += lo << (bits * remainder)
        upper[component] += hi << (bits * remainder)
    min_sq, max_sq = 0, 0
    for lo, hi in zip(lower, upper):
        min_sq += max(lo, -hi, 0)**2
        max_sq += max(hi, -lo)**2
    return min_sq, max_sq


def sqrt_upper(n):
    s = isqrt(n)
    return s if s*s == n else s + 1


def cover(terms, chart):
    positive, whole = (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(1))
    domain = [whole] * 4
    if chart < 0:
        domain[0] = domain[2] = positive
    else:
        domain[chart] = positive
        domain[2 if chart < 2 else 0] = positive
    table = integer_table(terms, chart)
    constants = {}
    for l in range(1, 6):
        j = N - l
        b = comb(12, j-1)
        constants[l] = (comb(12, j) + 12*b + comb(12, j-2), b)

    pending = [(domain, 0)]
    depths, witnesses = Counter(), Counter()
    while pending:
        box, depth = pending.pop()
        bits = max(max(lo.denominator, hi.denominator) for lo, hi in box).bit_length() - 1
        ranges = [interval_powers_numerator(*part, bits) for part in box]
        h = 1 << bits if chart < 0 else ranges[chart][1][1]
        c6 = sqrt_upper(norm_squared(table[6], ranges, bits)[1])
        c7 = sqrt_upper(norm_squared(table[7], ranges, bits)[1])
        for l in range(5, 0, -1):
            a, b = constants[l]
            bound = a*c7*h**(7-l) + b*c6*h**(6-l)
            if norm_squared(table[l], ranges, bits)[0] > bound**2:
                witnesses[l] += 1
                depths[depth] += 1
                break
        else:
            if depth >= 80:
                raise ArithmeticError(f"unresolved chart {chart} box {box}")
            axis = max(range(4), key=lambda i: box[i][1] - box[i][0])
            lo, hi = box[axis]
            mid = (lo + hi) / 2
            for half in [(lo, mid), (mid, hi)]:
                child = box.copy()
                child[axis] = half
                pending.append((child, depth + 1))
    fraction = sum(Fraction(n, 2**d) for d, n in depths.items())
    assert fraction == 1
    return {"excluded_leaves": sum(witnesses.values()), "max_depth": max(depths),
            "covered_fraction_of_chart": str(fraction),
            "leaves_by_witness_harmonic": dict(sorted(witnesses.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 224
    terms = field_terms(Fraction(2), "independent")
    assert abs(terms[7, 0, 0, 0, 0]) > 0
    checks = physical_check(terms)
    names = ["central", "left_swap", "right_swap", "R1_field", "L1_field"]
    charts = {name: cover(terms, i-1) for i, name in enumerate(names)}
    result = {"model": "literal d=7 seven-bit leading symbol", "mass": "2",
              "Re_kappaL": "0", "Re_kappaR": "0",
              "mu_eta_Im_kappaL_Im_kappaR": "four independent arbitrary real amplitudes",
              "excludes_at_least_12_unit_roots_counting_multiplicity": True,
              "coefficient_Arb_precision_bits": ctx.prec, "common_dyadic_exponent": COEFFICIENT_BITS,
              "box_arithmetic": "exact integers", "independent_physical_determinant_checks": checks,
              "excluded_leaves": sum(c["excluded_leaves"] for c in charts.values()), "charts": charts}
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
