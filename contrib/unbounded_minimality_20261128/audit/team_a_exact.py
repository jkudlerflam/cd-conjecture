#!/usr/bin/env python3
"""Independent exact check of Team A's n=2 seven-state scalar seed.

Uses a Cayley-Hamilton polynomial instead of matrix inversion, and
rectangular rational complex intervals instead of midpoint chord balls.
No Team A Python implementation is imported. Only its saved hopping is
read for an exact comparison; the root boxes are independently isolated.
"""

from fractions import Fraction as F
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import time


def mm(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def interval_product(a, b):
    candidates = [x * y for x in a for y in b]
    return min(candidates), max(candidates)


def interval_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def interval_subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def complex_box_product(a, b):
    return (interval_subtract(interval_product(a[0], b[0]), interval_product(a[1], b[1])),
            interval_add(interval_product(a[0], b[1]), interval_product(a[1], b[0])))


def unit_circle_box(lo, hi):
    real_arguments = [lo, hi] + ([F(0)] if lo <= 0 <= hi else [])
    imag_arguments = [lo, hi] + [F(x) for x in (-1, 1) if lo <= x <= hi]
    real_values = [(1 - x * x) / (1 + x * x) for x in real_arguments]
    imag_values = [2 * x / (1 + x * x) for x in imag_arguments]
    return ((min(real_values), max(real_values)), (min(imag_values), max(imag_values)))


def value(coefficients, x):
    result = F(0)
    for c in coefficients:
        result = result * x + c
    return result


def resolvent_polynomial():
    # K=4I-(Adj(path3) tensor I+I tensor Adj(path3)). Its five
    # distinct eigenvalues give p(K)=0 for the polynomial below.
    ident = [[int(i == j) for j in range(9)] for i in range(9)]
    k = [[4 * int(i == j)
          - int(i // 3 == j // 3 and abs(i % 3 - j % 3) == 1)
          - int(i % 3 == j % 3 and abs(i // 3 - j // 3) == 1)
          for j in range(9)] for i in range(9)]
    powers = [ident]
    for _ in range(5):
        powers.append(mm(powers[-1], k))
    poly = [-448, 816, -520, 150, -20, 1]
    assert all(sum(poly[r] * powers[r][i][j] for r in range(6)) == 0
               for i in range(9) for j in range(9))
    r = [[F(sum(poly[p + 1] * powers[p][i][j] for p in range(5)), 448)
          for j in range(9)] for i in range(9)]
    assert mm(k, r) == ident
    source_vector = [row[6] for row in r]
    hopping = [[-2 * sum(source_vector[3*i+b] * r[3*i+b][3*a+j] * source_vector[3*a+j]
                        for a in range(3) for b in range(3))
                for j in range(2)] for i in range(2)]
    return hopping, poly


def chiral_roots(t):
    symmetric = [[(t[i][j] + t[j][i]) / 2 for j in range(2)] for i in range(2)]
    a = (t[0][1] - t[1][0]) / 2
    det_s = symmetric[0][0] * symmetric[1][1] - symmetric[0][1] ** 2
    det_t = t[0][0] * t[1][1] - t[0][1] * t[1][0]
    assert det_t == det_s + a * a
    assert det_s < 0 and det_t < 0
    center, radius, delta = F(1, 5), F(2, 3), F(1, 10000)
    scale = -4 * det_t
    # det h=scale*(radius^2-(cos k-center)^2)-4*a*delta*sin k-delta^2.
    # Substitute cos=(1-u^2)/(1+u^2), sin=2u/(1+u^2).
    coefficients = [scale * (radius**2 - (1 + center)**2) - delta**2,
                    -8 * a * delta,
                    2 * scale * (radius**2 + 1 - center**2) - 2 * delta**2,
                    -8 * a * delta,
                    scale * (radius**2 - (1 - center)**2) - delta**2]
    for u in (F(-2), F(-7, 5), F(-1, 3), F(0), F(1, 4), F(3, 2), F(4)):
        cosine, sine = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        direct = scale*(radius**2-(cosine-center)**2)-4*a*delta*sine-delta**2
        assert value(coefficients, u) == direct * (1+u*u)**2
    roots = []
    for lo, hi in ((F(-179,100), F(-178,100)), (F(-24,100), F(-23,100)),
                   (F(30,100), F(31,100)), (F(153,100), F(154,100))):
        left_value, right_value = value(coefficients, lo), value(coefficients, hi)
        assert left_value * right_value < 0
        for _ in range(48):
            mid = (lo + hi) / 2
            mid_value = value(coefficients, mid)
            assert mid_value != 0
            if left_value * mid_value < 0:
                hi, right_value = mid, mid_value
            else:
                lo, left_value = mid, mid_value
        assert left_value * right_value < 0
        roots.append((lo, hi))
    assert coefficients[0] != 0
    # Four disjoint sign-changing boxes exhaust degree four: all roots simple.
    z_boxes = [unit_circle_box(lo, hi) for lo, hi in roots]
    pairs = list(itertools.combinations_with_replacement(range(4), 2))
    product_boxes = [complex_box_product(z_boxes[i], z_boxes[j]) for i, j in pairs]
    margins = []
    for p, q in itertools.combinations(range(len(pairs)), 2):
        coordinate_separations = [max(F(0), product_boxes[p][axis][0]-product_boxes[q][axis][1],
                                       product_boxes[q][axis][0]-product_boxes[p][axis][1])
                                  for axis in (0, 1)]
        infinity_distance = max(coordinate_separations)
        assert infinity_distance > 0
        margins.append((infinity_distance, pairs[p], pairs[q]))
    margin, first_pair, second_pair = min(margins)
    assert margin > F(1, 5)
    return dict(det_s=str(det_s), det_t=str(det_t), antisymmetric_coefficient=str(a),
                quartic_descending=[str(x) for x in coefficients],
                independent_tangent_boxes=[[str(lo), str(hi)] for lo, hi in roots],
                root_angles_decimal=[2*math.atan(float((lo+hi)/2)) for lo,hi in roots],
                all_four_roots_simple_exact=True, all_10_pair_products_distinct_exact=True,
                comparisons=len(margins), chord_lower_bound=str(margin),
                chord_lower_bound_decimal=float(margin), simple_rational_chord_lower_bound="1/5",
                closest_pair_boxes=[first_pair, second_pair])


def physical_control_profiles():
    # Orthonormal n=2 vacuum clock probabilities, from path3's ground vector.
    weights = [F(1, 4), F(1, 2), F(1, 4)]
    left = [sum(weights[i+1:]) for i in range(2)]
    left_swap, right_swap = weights[2], weights[0]
    assert left == [F(3, 4), F(1, 4)]
    assert left_swap + right_swap == F(1, 2)
    # |L1 L0><L0 L1| and its R partner act only when both bits are
    # on the same side; an imaginary microscopic amplitude +2i delta
    # therefore gives logical upper offdiagonal +i delta.
    return dict(left_number_profile=[str(x) for x in left],
                same_complex_swap_profile=str(left_swap+right_swap),
                imaginary_microscopic_to_logical_factor="1/2",
                real_controls="mu I+eta diag(3/4,1/4)+(Re kappa/2) sigma_x",
                imaginary_control="upper offdiagonal +Im(kappa)/2 times i")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--compare-live", action="store_true",
                        help="also require the live Team A JSON to equal the preserved input snapshot")
    args = parser.parse_args()
    start = time.perf_counter()
    repository = Path(__file__).resolve().parents[3]
    original_source = "contrib/unbounded_smaller_d_20261128/compression_rules/exact_seed7.json"
    source = Path(__file__).with_name("inputs") / "team_a_seed7_20261128.json"
    expected_sha256 = "208bfd40f174b2dd78a2b89dccf12493942d04d262a0ebf728f7b49499e33d13"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == expected_sha256
    if args.compare_live:
        assert (repository / original_source).read_bytes() == source.read_bytes()
    source_data = json.loads(source.read_text())
    hopping, poly = resolvent_polynomial()
    assert hopping == [[F(x) for x in row] for row in source_data["T"]]
    result = dict(status="all independent exact assertions passed", microscopic_dimension_claim=7,
                  payload_flavours_checked=2,
                  scope="scalar leading coefficient, physical first-order control projections, finite band nonresonance; not full microscopic IR",
                  source=str(source.relative_to(repository)), source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  original_peer_source=original_source, original_peer_sha256=expected_sha256,
                  live_peer_comparison_requested=args.compare_live,
                  resolvent_method="Cayley-Hamilton polynomial, no inversion or imported candidate implementation",
                  minimal_polynomial_ascending=poly,
                  T=[[str(x) for x in row] for row in hopping],
                  T_matches_team_a_exactly=True,
                  physical_control_profiles=physical_control_profiles(),
                  chiral_band_certificate=chiral_roots(hopping),
                  elapsed_seconds=time.perf_counter()-start)
    destination = Path(__file__).with_name("team_a_exact.json")
    destination.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"status": result["status"], "T_matches": True,
                      "pair_chord_margin_lower_bound": result["chiral_band_certificate"]["chord_lower_bound_decimal"],
                      "runtime_seconds": result["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
