"""Two compact Cayley charts, rational path solves and exact integer matrix minors.

This file uses only the Python standard library. The row recursion verifies each
equation of the physical square-grid resolvent exactly before dyadic rounding.
"""
import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
import json
from math import comb, isqrt
from pathlib import Path
import sys

CONTRIB = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CONTRIB / "d7_larger_n_20261129" / "audit"))
from algebraic_n5 import isolate_chart, round_out, strict_sign
from certify import lagrange_basis, summary_roots
from physical import carrier_hopping, clock_controls, onsite_matrix
sys.path.insert(0, str(CONTRIB / "d7_campaign_20261129"))
from seven_bit_transfer import clock_weight_bounds
from path_transfer import hopping_matrix


def directed(x, rounding, digits=19):
    with localcontext() as ctx:
        ctx.prec = digits
        ctx.rounding = rounding
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def clock(n, bits, mass):
    if n == 7:
        intervals = clock_weight_bounds(bits)
        weights = [(lo + hi) / 2 for lo, hi in intervals]
        total_error = sum((hi - lo) / 2 for lo, hi in intervals)
        assert mass > 0 and mass**2 > 4 - 18 * intervals[0][0]
        return weights, total_error
    if n != 8:
        raise ValueError("the clock reconstruction covers n=7 and n=8")
    den = 2**bits
    lo = F(isqrt(5 * den**2), den)
    hi = lo + F(1, den)
    assert lo**2 < 5 < hi**2 and mass > 0 and mass**2 > (5 + hi) / 2
    s = (lo + hi) / 2
    half = [(3 - s) / 40, (5 - s) / 40, (3 + s) / 40, (5 + s) / 40]
    weights = half + [F(1, 5)] + half[::-1]
    assert min(weights) > 0 and sum(weights) == 1
    p = [x / 40 for x in (37 + s, 32 + 2*s, 29 + s, F(24), F(16), 11 - s, 8 - 2*s, 3 - s)]
    assert clock_controls(weights) == (p, p[1:], [1 - q for q in p[:-1]])
    return weights, 8 * (hi - lo) / 80


def rounded_matrices(data, bits, cross_check):
    n = data["n"]
    mass, mu, eta = (F(data[key]) for key in ("mass", "mu", "eta"))
    left, right = (list(map(F, data[key])) for key in ("kappaL", "kappaR"))
    weights, weight_error = clock(n, bits, mass)
    transfer = carrier_hopping(n, mass)
    if cross_check:
        assert transfer == hopping_matrix(n, mass)
    centre = onsite_matrix(weights, mu, eta, left, right)
    scale = 2**bits
    t = [[round(x * scale) for x in row] for row in transfer]
    m = [[(round(re * scale), round(im * scale)) for re, im in row] for row in centre]
    # Each hopping error has spectral norm <= n/(2*scale). A row of M
    # has one real diagonal and at most two complex upper/lower neighbours.
    err = F(2*n + 5, 2*scale) + weight_error*(abs(eta) + 2*sum(map(abs, left + right)))
    return t, m, scale, err


def chart_matrix(m, t, q):
    n = len(t)
    return [[((1 + q*q)*m[i][j][0] + (1 - q*q)*(t[i][j] + t[j][i]),
              (1 + q*q)*m[i][j][1] + 2*q*(t[i][j] - t[j][i]))
             for j in range(n)] for i in range(n)]


def det_and_trace_adj(matrix):
    """Return det(A) and the linear coefficient of det(A+yI), integrally."""
    states = {0: (1, 0, 0, 0)}
    for i, row in enumerate(matrix):
        following = {}
        for used, (re, im, dre, dim) in states.items():
            for j, (a, b) in enumerate(row):
                bit = 1 << j
                if used & bit:
                    continue
                mask = used | bit
                s = -1 if (used >> (j + 1)).bit_count() % 2 else 1
                r, v, dr, dv = following.get(mask, (0, 0, 0, 0))
                following[mask] = (
                    r + s*(re*a - im*b), v + s*(re*b + im*a),
                    dr + s*(dre*a - dim*b + (re if i == j else 0)),
                    dv + s*(dre*b + dim*a + (im if i == j else 0)))
        states = following
    (re, im, dre, dim), = states.values()
    assert im == dim == 0
    return re, dre


def polynomial_enclosure(grid, samples, bits):
    centre, radius = [F(0)]*len(grid), [F(0)]*len(grid)
    for basis, (value, error) in zip(lagrange_basis(grid), samples, strict=True):
        centre = [c + w*value for c, w in zip(centre, basis)]
        radius = [r + abs(w)*error for r, w in zip(radius, basis)]
    return [round_out((c - r, c + r), bits) for c, r in zip(centre, radius)]


def polynomials(m, t, scale, err, bits):
    n = len(t)
    grid = list(range(-n, n + 1))
    determinants, cofactors = [], []
    for q in grid:
        matrix = chart_matrix(m, t, q)
        d, c = det_and_trace_adj(matrix)
        norm = F(max(sum(abs(a) + abs(b) for a, b in row) for row in matrix), scale)
        radius = (1 + q*q)*err
        upper = norm + radius
        determinants.append((F(d, scale**n), n*radius*upper**(n - 1)))
        cofactors.append((F(c, scale**(n - 1)), n*(n - 1)*radius*upper**(n - 2)))
    return (polynomial_enclosure(grid, determinants, bits),
            polynomial_enclosure(grid[1:-1], cofactors[1:-1], bits))


def inertia_at_pi(m, t):
    # The q^(2n) determinant coefficient encloses the straight homotopy
    # from this exact dyadic centre to the true physical symbol at k=pi.
    n = len(t)
    grid = list(range(n + 1))
    samples = []
    for y in grid:
        matrix = [[(m[i][j][0] - t[i][j] - t[j][i] + (y if i == j else 0), m[i][j][1])
                   for j in range(n)] for i in range(n)]
        samples.append(det_and_trace_adj(matrix)[0])
    coefs = [sum(w*value for w, value in zip(column, samples))
             for column in zip(*lagrange_basis(grid))]
    assert coefs[0] and coefs[-1] == 1
    signs = [(j, 1 if c > 0 else -1) for j, c in enumerate(coefs) if c]
    variations = lambda seq: sum(a != b for a, b in zip(seq, seq[1:]))
    negative = variations([s for j, s in signs])  # positive roots of det(yI+H)
    positive = variations([s * (-1)**j for j, s in signs])
    assert negative + positive == n
    return negative


def angle_order(root):
    # Sorted exact chart coordinates in physical momentum order on (-pi,pi).
    lo, hi = map(F, root["bracket"])
    if root["chart"] == "tan":
        return 1, lo
    if hi <= 0:
        return 0, -hi
    if lo >= 0:
        return 2, -hi
    raise ArithmeticError("refine the cotangent bracket off the excluded k=pi seam")


def check(data, bits, root_bits, cross_check):
    if bits <= root_bits + 16 or root_bits < 16:
        raise ValueError("allow at least 16 more coefficient than bracket bits")
    n = data["n"]
    t, m, scale, err = rounded_matrices(data, bits, cross_check)
    p, c = polynomials(m, t, scale, err, bits - 16)
    assert strict_sign(p[-1]), "unresolved k=pi anchor, raise --bits"
    boxes, cover = [], {}
    for name, coefficients in [("tan", p), ("cot", p[::-1])]:
        local, cover[name] = isolate_chart(coefficients, root_bits)
        boxes.extend((name, a, b) for a, b in local)
    summary = summary_roots(boxes, p, c)
    roots = sorted(summary["roots"], key=angle_order)
    at_pi = below = inertia_at_pi(m, t)
    points, speeds, right_movers = [], [], 0
    for root in roots:
        lo, hi = map(F, root["physical_slope_interval"])
        assert lo*hi > 0
        right_movers += int(lo > 0)
        negative = below - int(lo > 0)
        assert 0 <= negative < n
        below = negative + int(hi < 0)
        speeds.append(min(abs(lo), abs(hi)))
        a, b = map(F, root["bracket"])
        points.append({"chart": root["chart"], "q": [directed(a, ROUND_FLOOR), directed(b, ROUND_CEILING)],
                       "dE_dk_cell": [directed(lo, ROUND_FLOOR), directed(hi, ROUND_CEILING)],
                       "negative_zero_positive": [negative, 1, n - negative - 1]})
    assert below == at_pi and 2*right_movers == len(roots)
    pair = summary["pair_product_chord"]
    lower = max(F(0), F(pair["lower_bound"])) if pair else None
    reciprocal = all(F(data[key][1]) == 0 for key in ("kappaL", "kappaR"))
    all_distinct = lower > 0 if lower is not None else None
    return {"input": data, "coefficient_bits": bits, "root_bits": root_bits,
            "row_and_companion_hopping_checked_equal": cross_check,
            "physical_symbol_rounding_norm_upper": directed(err, ROUND_CEILING),
            "two_chart_cover": cover, "real_simple_roots": len(roots), "right_movers": right_movers,
            "left_movers": len(roots) - right_movers, "at_pi_negative_positive": [at_pi, n - at_pi],
            "minimum_abs_cell_speed_lower": directed(min(speeds), ROUND_FLOOR) if speeds else None,
            "minimum_root_chord_lower": directed(F(summary["root_chord"]["lower_bound"]), ROUND_FLOOR) if len(roots) > 1 else None,
            "unordered_pairs_with_repetition": summary["unordered_pairs"],
            "distinct_pair_comparisons": comb(summary["unordered_pairs"], 2),
            "positive_pair_separation_certified": all_distinct,
            "exact_opposite_pair_collision": reciprocal and len(roots) >= 4,
            "minimum_pair_chord_lower": directed(lower, ROUND_FLOOR) if lower is not None else None,
            "roots_in_increasing_cell_momentum": points}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--bits", type=int, default=384)
    parser.add_argument("--root-bits", type=int, default=70)
    parser.add_argument("--cross-check-transfer", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = check(json.loads(args.input.read_text()), args.bits, args.root_bits, args.cross_check_transfer)
    result_text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(result_text)
    else:
        print(result_text, end="")


if __name__ == "__main__":
    main()
