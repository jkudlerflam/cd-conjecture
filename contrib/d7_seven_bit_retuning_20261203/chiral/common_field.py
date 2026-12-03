"""Exclude twelve unit roots at mass two for imaginary swaps and a common field.

All three control amplitudes range independently over the real line.
"""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
import json
from math import comb
from pathlib import Path
import sys

from flint import acb, arb, ctx

from imaginary_sector import N, SCALE, ball, coefficient_terms, powers, rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "certificate"))
from certify import physical_matrices


def check_physical_determinants(terms):
    # Exact dyadics in the normalized variables (u,v,xi). Rebuild the
    # original physical hopping by the independent two-carrier grid.
    samples = [(0, 0, 0), (Fraction(1, 8), Fraction(-3, 16), Fraction(9, 16)),
               (64, -35, -63), (Fraction(-5, 4), Fraction(7, 8), 4)]
    ws = [Fraction(2), Fraction(-5, 4), Fraction(5, 8)]

    def literal(value):
        q = Fraction(value) / SCALE
        return str(Decimal(q.numerator) / Decimal(q.denominator))

    for u, v, xi in samples:
        inputs = {"n": N, "mass": "2", "mu": literal(xi), "eta": "0",
                  "kappaL": ["0", literal(u)], "kappaR": ["0", literal(v)]}
        onsite, hopping = physical_matrices(inputs)
        scalar = acb(0, -rational(xi))
        for test in ws:
            w = rational(test)
            physical = SCALE * (acb(0, -1) * onsite + w * hopping - hopping.transpose() / w)
            polynomial = sum(co * w**l * rational(u)**j * rational(v)**k * scalar**s
                             for (l, j, k, s), co in terms.items())
            if not polynomial.overlaps(physical.det()):
                raise ArithmeticError("coefficients disagree with direct physical determinant")
    return len(samples) * len(ws)


def chart_terms(terms, chart):
    coefficients = {l: {} for l in range(1, N + 1)}
    for (l, j, k, s), value in terms.items():
        if l < 1:
            continue
        h = N - l - j - k - s
        if chart == "central":
            power = (j, k, s)
        elif chart == "left":
            power = (h, k, s)
        elif chart == "right":
            power = (h, j, s)
        else:
            power = (h, j, k)
        # Physical diagonal field contributes (-i*xi)^s.
        key = (*power, s % 2)
        table = coefficients[l]
        table[key] = table.get(key, 0) + (-1)**((s+1)//2) * value
    return coefficients


def cover(terms, chart):
    positive, whole = (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(1))
    domain = {"central": [whole, whole, positive], "left": [positive, whole, positive],
              "right": [positive, whole, positive], "field": [positive, whole, whole]}
    coefficients = chart_terms(terms, chart)
    constants = {}
    for l in range(1, 6):
        j = N - l
        b = comb(12, j-1)
        constants[l] = (comb(12, j) + 12*b + comb(12, j-2), b)

    pending = [(domain[chart], 0)]
    depths, witnesses = Counter(), Counter()
    while pending:
        box, depth = pending.pop()
        p, q, r = [powers(ball(a, b), 6) for a, b in box]
        h = powers(arb(1), 6) if chart == "central" else p

        def magnitude(l):
            real, imag = arb(0), arb(0)
            for (i, j, k, imaginary), val in coefficients[l].items():
                term = p[i] * q[j] * r[k] * val
                if imaginary:
                    imag += term
                else:
                    real += term
            return abs(acb(real, imag))

        c6, c7 = magnitude(6), magnitude(7)
        for l in range(5, 0, -1):
            a, b = constants[l]
            if magnitude(l) > a*c7*h[7-l] + b*c6*h[6-l]:
                witnesses[l] += 1
                depths[depth] += 1
                break
        else:
            if depth >= 80:
                raise ArithmeticError(f"Unresolved {chart} box at {box}")
            axis = max(range(3), key=lambda i: box[i][1] - box[i][0])
            lo, hi = box[axis]
            mid = (lo + hi) / 2
            for half in [(lo, mid), (mid, hi)]:
                child = box.copy()
                child[axis] = half
                pending.append((child, depth + 1))
    area = sum(Fraction(n, 2**d) for d, n in depths.items())
    assert area == 1
    return {"excluded_leaves": sum(witnesses.values()), "max_depth": max(depths),
            "covered_fraction_of_chart": str(area),
            "leaves_by_witness_harmonic": dict(sorted(witnesses.items()))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 224
    terms = coefficient_terms(Fraction(2), common_field=True)
    assert abs(terms[7, 0, 0, 0]) > 0
    checks = check_physical_determinants(terms)
    charts = {c: cover(terms, c) for c in ("central", "left", "right", "field")}
    result = {"model": "literal d=7 seven-bit leading symbol", "mass": "2",
              "eta": "0", "Re_kappaL": "0", "Re_kappaR": "0",
              "mu_Im_kappaL_Im_kappaR": "three independent arbitrary real amplitudes",
              "excludes_at_least_12_unit_roots_counting_multiplicity": True,
              "precision_bits": ctx.prec, "independent_physical_determinant_checks": checks,
              "excluded_leaves": sum(c["excluded_leaves"] for c in charts.values()), "charts": charts}
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
