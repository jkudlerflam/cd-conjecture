"""Independent mass-two exclusion via grid determinants and Bernstein coefficients.

Uses only the physical grid solver from ../certificate/certify.py. The
branch-and-bound certificate uses squared coefficient inequalities and
bivariate Bernstein restriction.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import json
from math import comb
from pathlib import Path
import sys

from flint import arb, arb_mat, arb_poly, ctx, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certificate"))
from certify import physical_matrices


N = 7


def interpolate(points, values, degree):
    polynomial = arb_poly.interpolate(points, values, algorithm="newton")
    return [polynomial[i] for i in range(degree + 1)]


def determinant_grid():
    """Interpolate 15 Laurent coefficients, then two degree-six swap variables."""
    inputs = {"n": N, "mass": "2", "mu": "0", "eta": "0",
              "kappaL": ["0", "1"], "kappaR": ["0", "0"]}
    onsite_left, carrier = physical_matrices(inputs)
    inputs.update(kappaL=["0", "0"], kappaR=["0", "1"])
    onsite_right, _ = physical_matrices(inputs)

    def real_part(matrix, component):
        return arb_mat([[getattr(matrix[i, j], component) for j in range(N)]
                        for i in range(N)])

    left, right = real_part(onsite_left, "imag"), real_part(onsite_right, "imag")
    t = 32 * real_part(carrier, "real")
    ws = [arb(j) for j in range(1, 2 * N + 2)]
    hopping = [w * t - t.transpose() / w for w in ws]
    sw = [arb(j) for j in range(-3, 4)]
    values = []
    for u in sw:
        rows = []
        for v in sw:
            onsite = u * left + v * right
            measured = [w**N * (onsite + h).det() for w, h in zip(ws, hopping)]
            co = interpolate(ws, measured, 2 * N)
            assert all((co[N-l] + co[N+l]).contains(0) for l in range(N + 1))
            rows.append(co[N+1:])
        values.append(rows)

    result = {}
    for l in range(1, N + 1):
        vp = [interpolate(sw, [row[j][l-1] for j in range(N)], N - 1)
              for row in values]
        table = {}
        for k in range(N):
            uv = interpolate(sw, [v[k] for v in vp], N - 1)
            for j, value in enumerate(uv):
                if j + k <= N-l and (N-l-j-k) % 2 == 0:
                    table[j, k] = value
                else:
                    assert value.contains(0)
        result[l] = table
    assert abs(result[N][0, 0]) > 0
    return result


def projected(poly, l, chart):
    result = {}
    for (j, k), val in poly.items():
        key = ((j, k) if chart == "central" else
               (N-l-j-k, k if chart == "left" else j))
        result[key] = result.get(key, 0) + val
    return result


def accumulate_square(target, coefficients, factor, first_shift):
    for (j, k), x in coefficients.items():
        for (a, b), y in coefficients.items():
            p = j + a + first_shift, k + b
            target[p] = target.get(p, 0) + factor * x * y


@cache
def to_bernstein(degree, left):
    # x=left+(1-left)*t. Expand x^p using t^j and then B_{i,degree}(t).
    return arb_mat([[sum(fmpq(comb(p, j) * comb(i, j), comb(degree, j))
                         * left**(p-j) * (1-left)**j
                         for j in range(min(p, i) + 1))
                     for p in range(degree + 1)]
                    for i in range(degree + 1)])


@cache
def cuts(degree):
    left = arb_mat([[fmpq(comb(k, i), 2**k) if i <= k else 0
                     for i in range(degree + 1)] for k in range(degree + 1)])
    right = arb_mat([[fmpq(comb(degree-k, i-k), 2**(degree-k)) if i >= k else 0
                      for i in range(degree + 1)] for k in range(degree + 1)])
    return left, right


def bernstein_polynomials(coeffs, chart):
    result = []
    c = {l: projected(poly, l, chart) for l, poly in coeffs.items()}
    for l in range(1, 6):
        j = N - l
        b = comb(12, j - 1)
        a = comb(12, j) + 12 * b + comb(12, j - 2)
        terms = {}
        accumulate_square(terms, c[l], 1, 0)
        accumulate_square(terms, c[6], -2 * b*b, 0 if chart == "central" else 2*(6-l))
        accumulate_square(terms, c[7], -2 * a*a, 0 if chart == "central" else 2*(7-l))
        degree = 2 * j
        powers = arb_mat(degree + 1, degree + 1)
        for ij, value in terms.items():
            powers[ij] = value
        x0 = -1 if chart == "central" else 0
        result.append(to_bernstein(degree, x0) * powers * to_bernstein(degree, -1).transpose())
    return result


def verify_chart(polynomials):
    pending = [(0, polynomials)]
    count = Counter()
    area = Fraction(0)
    max_depth = 0
    while pending:
        depth, values = pending.pop()
        max_depth = max(depth, max_depth)
        for l in range(5, 0, -1):
            if all(x > 0 for x in values[l-1]):
                count[l] += 1
                area += Fraction(1, 2**depth)
                break
        else:
            if depth >= 80:
                raise ArithmeticError("Bernstein subdivision failed to resolve an exclusion")
            children = [[], []]
            for matrix in values:
                for group, transform in zip(children, cuts(matrix.nrows() - 1)):
                    group.append(matrix * transform.transpose() if depth % 2 == 0
                                 else transform * matrix)
            pending.extend((depth + 1, group) for group in children)
    assert area == 1
    return {"excluded_leaves": sum(count.values()), "max_depth": max_depth,
            "covered_fraction_of_chart": str(area),
            "leaves_by_witness_harmonic": dict(sorted(count.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 512
    coeffs = determinant_grid()
    checks = {chart: verify_chart(bernstein_polynomials(coeffs, chart))
              for chart in ("central", "left", "right")}
    report = {"model": "literal seven-bit d=7, mass 2, zero fields and imaginary swaps",
              "excludes_at_least_12_unit_roots_counting_multiplicity": True,
              "method": "direct grid hopping, determinant interpolation, bivariate Bernstein bounds",
              "precision_bits": ctx.prec, "charts": checks}
    output = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
