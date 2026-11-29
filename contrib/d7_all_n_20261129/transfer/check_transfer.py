"""Small seven-state transfer checks using a rational grid and spectral residues.

Run without dependencies from any directory. The only read-only inputs are
the published n=2,3 fraction tables. Output contains no variable timing data.
"""

import argparse
import cmath
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
import hashlib
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]
CANDIDATES = {
    2: "unbounded_smaller_d_20261128/compression_rules/exact_seed7.json",
    3: "unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json",
}


def inverse(matrix):
    size = len(matrix)
    rows = [row[:] + [F(i == j) for j in range(size)] for i, row in enumerate(matrix)]
    for k in range(size):
        # Positive definiteness of the pair-path matrix gives positive pivots.
        pivot = rows[k][k]
        assert pivot > 0
        rows[k] = [entry / pivot for entry in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[k]:
                coeff = row[k]
                rows[i] = [x - coeff * y for x, y in zip(row, rows[k])]
    return [row[size:] for row in rows]


def grid_gram(n, a):
    side = n + 1
    points = [(i, j) for i in range(side) for j in range(side)]
    matrix = [[2 * a if p == q else F(-int(abs(p[0] - q[0]) + abs(p[1] - q[1]) == 1))
               for q in points] for p in points]
    resolvent = inverse(matrix)
    endpoint = resolvent[0]
    result = [[2 * sum(endpoint[r * side + i] * resolvent[r * side + i][j * side + s]
                       * endpoint[j * side + s] for i in range(side) for j in range(side))
               for s in range(side)] for r in range(side)]
    assert result == [list(row) for row in zip(*result)]
    return result


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1) ** j * x * determinant([r[:j] + r[j + 1:] for r in matrix[1:]])
               for j, x in enumerate(matrix[0]))


def spectral_coefficients(n):
    # w = 1 throughout these checks. Roots of the path continuants.
    if n == 2:
        root = D(2).sqrt()
        eigenvalues = [root, D(0), -root]
    elif n == 3:
        g = (1 + D(5).sqrt()) / 2
        eigenvalues = [g, g - 1, 1 - g, -g]
    elif n == 4:
        root = D(3).sqrt()
        eigenvalues = [root, D(1), D(0), -D(1), -root]
    else:
        raise ValueError("Closed-form eigenvalues implemented for n=2,3,4.")
    residues = []
    for u, x in enumerate(eigenvalues):
        vals = [D(1), x]
        for _ in range(2, n + 1):
            vals.append(x * vals[-1] - vals[-2])
        derivative = math.prod(x - y for v, y in enumerate(eigenvalues) if u != v)
        residues.append([vals[n - r] / derivative for r in range(n + 1)])
    slopes = [[z * z for z in row] for row in residues]
    constants = [[2 * residues[u][r] * sum(
        residues[v][r] / (x - y) for v, y in enumerate(eigenvalues) if v != u
    ) for r in range(n + 1)] for u, x in enumerate(eigenvalues)]
    return eigenvalues, slopes, constants


def spectral_gram(data, a):
    eigenvalues, slopes, constants = data
    size = len(eigenvalues)
    gram = [[D(0)] * size for _ in eigenvalues]
    for u, left in enumerate(eigenvalues):
        for v, right in enumerate(eigenvalues):
            gap = 2 * a - left - right
            for r in range(size):
                for s in range(size):
                    au, bu = slopes[u][r], constants[u][r]
                    av, bv = slopes[v][s], constants[v][s]
                    gram[r][s] += 2 * au * av / gap ** 3 + (au * bv + bu * av) / gap ** 2 + bu * bv / gap
    return gram


def active(gram):
    n = len(gram) - 1
    return [[-gram[n - i][j] for j in range(n)] for i in range(n)]


def exterior_norm(matrix, k):
    subsets = list(combinations(range(len(matrix)), k))
    return sum(determinant([[matrix[i][j] for j in cols] for i in rows]) ** 2
               for rows in subsets for cols in subsets).sqrt()


def wedge_norm(a, b):
    return sum((a[i] * b[j] - b[i] * a[j]) ** 2 for i, j in combinations(range(len(a)), 2)).sqrt()


def pole_check(n, data):
    eigenvalues, slopes, constants = data
    a_left, a_right = slopes[0][:0:-1], slopes[0][:-1]
    b_left, b_right = constants[0][:0:-1], constants[0][:-1]
    c1 = (sum(x * x for x in a_left) * sum(y * y for y in a_right)).sqrt() / 4
    c2 = wedge_norm(a_left, b_left) * wedge_norm(a_right, b_right) / 16
    assert c1 > 0 and c2 > 0
    b_over_a = [b / a for b, a in zip(constants[0], slopes[0])]
    assert all(b > c for b, c in zip(b_over_a, b_over_a[1:]))
    estimates = []
    for gap in [D("1e-2"), D("1e-4"), D("1e-6")]:
        t = active(spectral_gram(data, eigenvalues[0] + gap))
        one = exterior_norm(t, 1)
        two = exterior_norm(t, 2)
        one_ratio, two_ratio = gap ** 3 * one / c1, gap ** 4 * two / c2
        if gap == D("1e-6"):
            assert abs(one_ratio - 1) < D("0.001") and abs(two_ratio - 1) < D("0.001")
        row = {"delta": str(gap), "delta^3_frob_over_limit": float(one_ratio),
               "delta^4_wedge2_frob_over_limit": float(two_ratio)}
        if n >= 3:
            row["wedge3_frob_over_wedge2_frob"] = float(exterior_norm(t, 3) / two)
        estimates.append(row)
    return {"delta^3_frob_limit": float(c1), "delta^4_wedge2_frob_limit": float(c2),
            "B_over_A": list(map(float, b_over_a)), "finite_gap_diagnostics": estimates}


def gauge_residual(t):
    n = len(t)
    cut = (n + 1) // 2
    p = [2 / (n + 2) * math.sin(math.pi * (j + 1) / (n + 2)) ** 2 for j in range(n + 1)]
    # An actual six-real-control point with independent nonzero chiral swaps.
    mu, eta, kl, kr = .15, -.23, .37 + .11j, -.13 + .09j
    onsite = [[0j] * n for _ in range(n)]
    for i in range(n):
        onsite[i][i] = mu + eta * sum(p[i + 1:])
        if i + 1 < n:
            onsite[i][i + 1] = kl * sum(p[i + 2:]) + kr * sum(p[:i + 1])
            onsite[i + 1][i] = onsite[i][i + 1].conjugate()
    keep = [[float(t[i][j]) if i >= cut > j else 0. for j in range(n)] for i in range(n)]
    residual = 0.
    for k in (.24, 1.73, 4.8):
        z = cmath.exp(1j * k)
        for i in range(n):
            for j in range(n):
                phase = z ** (int(j >= cut) - int(i >= cut))
                gauged = phase * (onsite[i][j] + z * keep[i][j] + z.conjugate() * keep[j][i])
                target = onsite[i][j] + keep[i][j] + keep[j][i]
                if {i, j} == {cut - 1, cut}:
                    target += onsite[i][j] * (phase - 1)
                residual = max(residual, abs(gauged - target))
    assert residual < 1e-14
    return residual


def finite_check(n):
    gram = grid_gram(n, F(2))
    data = spectral_coefficients(n)
    spectral = spectral_gram(data, D(2))
    error = max(abs(D(g.numerator) / D(g.denominator) - s)
                for rowg, rows in zip(gram, spectral) for g, s in zip(rowg, rows))
    assert error < D("1e-70")
    full_order = range(n + 1)
    assert all(determinant([row[:k] for row in gram[:k]]) > 0 for k in range(1, n + 2))
    # pi < 355/113, so these are conservative rational checks of the analytic upper bound.
    bound_fractions = [F(355, 113) * gram[r][s] * (4 * (r + s + 2) ** 2 - 1) / 4
                       for r in full_order for s in full_order]
    assert all(0 < f < 1 for f in bound_fractions)
    t = active(gram)
    output = {"n": n, "a": 2, "w": 1, "exact_G": [[str(x) for x in row] for row in gram],
              "spectral_vs_rational_max_abs": str(error),
              "largest_upper_bound_fraction": float(max(bound_fractions)),
              "corner_gauge_max_entry_residual": gauge_residual(t)}
    if n in CANDIDATES:
        path = CONTRIB / CANDIDATES[n]
        candidate = json.loads(path.read_text())
        assert t == [[F(x) for x in row] for row in candidate["T"]]
        output["prior_exact_T"] = {"file": CANDIDATES[n], "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                                   "all_entries_equal": True}
        output["pole"] = pole_check(n, data)
    return output


def heat_minor_check():
    eig, slopes, constants = spectral_coefficients(4)
    def scaled(t, r):
        return sum((a[r] * t + b[r]) * ((x - eig[0]) * t).exp()
                   for x, a, b in zip(eig, slopes, constants))
    times = [[D(".02"), D(".04"), D(".06")], [D(30), D(31), D(32)]]
    minors = [determinant([[scaled(t, r) for r in range(3)] for t in ts]) for ts in times]
    assert minors[0] > 0 > minors[1]
    return {"n": 4, "w": 1, "columns": [0, 1, 2], "times": [[str(t) for t in ts] for ts in times],
            "det_after_exp_minus_lambda0_t_row_scaling": [float(q) for q in minors],
            "scope": "Numerical examples. The two signs follow analytically at sufficiently early and late times."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 90
        result = {"method": "Exact rational two-path grid; independent decimal partial fractions and direct heat integrals.",
                  "decimal_precision": ctx.prec,
                  "scope": "Leading seven-state quadratic transfer only. No finite-coupling or infrared assertion.",
                  "finite_cases": [finite_check(n) for n in (2, 3, 4)], "temporal_TP3_test": heat_minor_check()}
        encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
