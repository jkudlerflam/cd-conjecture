"""Exclude twelve unit roots at mass two for arbitrary purely imaginary swaps.

Run with Python, NumPy-independent python-flint 0.9, and the repository's
rational path-transfer recurrence. All proof comparisons use Arb enclosure.
"""
import argparse
import json
from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
import sys

from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "contrib" / "d7_all_n_20261129"))
from path_transfer import hopping_matrix


N = 7
SCALE = 32


def rational(value):
    return arb(value.numerator) / value.denominator


def field_terms(mass, fields="none"):
    """Expand the grid determinant with zero, common or independent data fields."""
    if fields not in ("none", "common", "independent"):
        raise ValueError("unknown data-field choice")
    t = [[SCALE * rational(x) for x in row] for row in hopping_matrix(N, mass)]
    weights = [(1 - (2 * arb.pi() * j / 9).cos()) / 9 for j in range(1, 9)]
    left = [sum(weights[j + 2:]) for j in range(N - 1)]
    right = [sum(weights[:j + 1]) for j in range(N - 1)]
    payload = [sum(weights[j + 1:]) for j in range(N)]
    level = {0: {(0, 0, 0, 0, 0): arb(1)}}
    for row in range(N):
        following = {}
        for mask, polynomial in level.items():
            for col in range(N):
                if mask & (1 << col):
                    continue
                sign = (-1) ** ((mask >> (col + 1)).bit_count())
                terms = [(1, 0, 0, 0, 0, sign * t[row][col]),
                         (-1, 0, 0, 0, 0, -sign * t[col][row])]
                if row == col:
                    if fields == "common":
                        terms.append((0, 0, 0, 1, 0, arb(sign)))
                    elif fields == "independent":
                        terms.extend([(0, 0, 0, 1, 0, sign * (1-payload[row])),
                                      (0, 0, 0, 0, 1, sign * payload[row])])
                if abs(col - row) == 1:
                    direction = sign * (col - row)
                    site = min(row, col)
                    terms.extend([(0, 1, 0, 0, 0, direction * left[site]),
                                  (0, 0, 1, 0, 0, direction * right[site])])
                target = following.setdefault(mask | (1 << col), {})
                for da, dj, dk, ds, df, weight in terms:
                    for (a, j, k, s, f), value in polynomial.items():
                        key = a + da, j + dj, k + dk, s + ds, f + df
                        target[key] = target.get(key, 0) + weight * value
        level = following
    values = level[(1 << N) - 1]
    # The transpose gives D(1/w,s) = -D(w,-s).
    for (l, j, k, s, f), value in values.items():
        assert (value + (-1)**(s+f) * values.get((-l, j, k, s, f), 0)).contains(0)
    return values


def coefficient_terms(mass, common_field=False):
    values = field_terms(mass, "common" if common_field else "none")
    return {(l, j, k, s): value for (l, j, k, s, _), value in values.items()}


def fourier_coefficients(mass):
    """c_l(u,v) on the zero-field slice, l = 1,...,7."""
    values = coefficient_terms(mass)
    result = {l: [(j, k, v) for (e, j, k, _), v in values.items() if e == l]
              for l in range(1, N + 1)}
    assert abs(result[N][0][2]) > 0
    return result


def powers(interval, n):
    result = [arb(1)]
    for _ in range(n):
        result.append(result[-1] * interval)
    return result


def ball(left, right):
    return arb(rational((left + right) / 2), rational((right - left) / 2))


def exclusion_chart(coeffs, chart, max_depth):
    # scale U = max(1,|u|,|v|), h=1/U and (x,y)=(u/U,v/U).
    # The projective boundary h=0 is included.
    if chart == "central":
        initial = (Fraction(-1), Fraction(1), Fraction(-1), Fraction(1))
    else:
        initial = (Fraction(0), Fraction(1), Fraction(-1), Fraction(1))
    stack = [(initial, 0)]
    counts = Counter()
    largest_depth = 0
    while stack:
        (a, b, c, d), depth = stack.pop()
        largest_depth = max(largest_depth, depth)
        first, second = ball(a, b), ball(c, d)
        if chart == "central":
            h, x, y = arb(1), first, second
        elif chart == "left":
            h, x, y = first, arb(1), second
        else:
            h, x, y = first, second, arb(1)
        xp, yp, hp = powers(x, 6), powers(y, 6), powers(h, 6)

        def coefficient(l):
            # This is c_l(u,v) divided by U^(7-l).
            return sum(value * xp[j] * yp[k] * hp[N-l-j-k]
                       for j, k, value in coeffs[l])

        c6, c7 = abs(coefficient(6)), abs(coefficient(7))
        for l in (5, 4, 3, 2, 1):
            index = N - l
            b1 = comb(12, index - 1)
            b0 = comb(12, index) + 12 * b1 + comb(12, index - 2)
            bound = b0 * c7 * hp[N-l] + b1 * c6 * hp[N-1-l]
            if abs(coefficient(l)) > bound:
                counts[l] += 1
                break
        else:
            if depth >= max_depth:
                raise ArithmeticError(f"Unresolved {chart} box at depth {depth}: {(a,b,c,d)}")
            if b - a >= d - c:
                mid = (a + b) / 2
                children = [(a, mid, c, d), (mid, b, c, d)]
            else:
                mid = (c + d) / 2
                children = [(a, b, c, mid), (a, b, mid, d)]
            stack.extend((child, depth + 1) for child in children)
    return {"excluded_leaves": sum(counts.values()), "max_depth": largest_depth,
            "leaves_by_witness_harmonic": dict(sorted(counts.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=Fraction, default=Fraction(2))
    parser.add_argument("--precision", type=int, default=224)
    parser.add_argument("--max-depth", type=int, default=80)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = args.precision
    coeffs = fourier_coefficients(args.mass)
    checks = {chart: exclusion_chart(coeffs, chart, args.max_depth)
              for chart in ("central", "left", "right")}
    result = {"model": "literal d=7 seven-bit leading symbol",
              "mass": str(args.mass), "mu": "0", "eta": "0",
              "Re_kappaL": "0", "Re_kappaR": "0",
              "Im_kappaL_and_Im_kappaR": "all real amplitudes",
              "excludes_at_least_12_unit_roots_counting_multiplicity": True,
              "precision_bits": ctx.prec, "normalization": SCALE, "charts": checks}
    content = json.dumps(result, indent=2) + "\n"
    if args.output is None:
        print(content, end="")
    else:
        args.output.write_text(content)


if __name__ == "__main__":
    main()
