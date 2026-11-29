"""Certify a simultaneous physical-parameter box around a ten-crossing n=5 point."""

import argparse
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt
import json
from pathlib import Path
import sys

from certify_wr1 import TEAM_A, controls, file_hash, matrices
from certify import distances
from physical import cmul, matrix_at

sys.path.append(str(TEAM_A.parent / "algebra"))
from robust_box import spectral_gap_lower


def dyadic_below(bound):
    value = F(1)
    while value >= bound:
        value /= 2
    return value


def robust(source, result_path):
    data = json.loads(source.read_text(), parse_float=str)
    result = json.loads(result_path.read_text())
    assert result["input_sha256"] == file_hash(source) and result["simple_real_momenta"] == 10
    t, m, rbox, err = matrices(data, result["clock_bits"])
    sep = F(result["pair_product_chord"]["lower_bound"])
    if sep <= 0:
        raise ValueError("This point has no certified distinct-pair margin.")
    s = dyadic_below(sep / 16)
    disks, guards = [], []
    for root in result["roots"]:
        lo, hi = map(F, root["bracket"])
        chart = root["chart"]
        centre = ((lo + hi) / 2).limit_denominator(10 ** 10)
        a, b = (centre - s) / (1 + centre * s), (centre + s) / (1 - centre * s)
        assert a < lo <= hi < b
        signs, lower = [], []
        for endpoint in (a, b):
            sign, previous = spectral_gap_lower(matrix_at(t, m, endpoint, chart))
            bound = previous / (1 + endpoint ** 2) - err
            assert bound > 0
            signs.append(sign)
            lower.append(bound)
        assert signs[0] == -signs[1]
        x, y = (1 - centre ** 2) / (1 + centre ** 2), 2 * centre / (1 + centre ** 2)
        disks.append((x if chart == "tan" else -x, y, 2 * s))
        guards.append({"chart": chart, "half_angle_ends": [str(a), str(b)], "signs": signs,
                       "min_abs_eigenvalue_lower": [str(x) for x in lower]})

    pairs = list(combinations_with_replacement(range(10), 2))
    products = [(*cmul(disks[i][:2], disks[j][:2]), disks[i][2] + disks[j][2]) for i, j in pairs]
    root_chords, pair_chords = distances(disks, list(range(10))), distances(products, pairs)
    assert F(root_chords["lower_bound"]) > 0 and F(pair_chords["lower_bound"]) > 0
    guard = min(F(x) for row in guards for x in row["min_abs_eigenvalue_lower"])
    mass = controls(data)[0]
    # The positive path spectral radius is sqrt(2+r); use a rational upper bound.
    squared, den = 2 + rbox[1], 10 ** 20
    rho = F(isqrt(squared.numerator * den ** 2 // squared.denominator) + 1, den)
    assert rho ** 2 > squared and mass > rho
    mass_neighborhood = min(F(1, 32), (mass - rho) / 2)
    inverse_norm = 1 / (2 * (mass - mass_neighborhood - rho))
    mass_lipschitz = 24 * inverse_norm ** 4
    weak_width = dyadic_below(guard / 12)
    mass_width = dyadic_below(min(mass_neighborhood, guard / (2 * mass_lipschitz)))
    assert 6 * weak_width + mass_lipschitz * mass_width < guard
    return {"inputs_sha256": {"physical_point": file_hash(source), "point_certificate": file_hash(result_path)},
            "spectral_guard_method_sha256": file_hash(TEAM_A.parent / "algebra" / "robust_box.py"),
            "guard_source_sha256": file_hash(Path(__file__)), "half_angle_shift_tangent": str(s),
            "twenty_endpoints": guards, "endpoint_guard_min_decimal": float(guard),
            "root_chord_lower_decimal": root_chords["lower_decimal"], "pair_chord_lower": pair_chords["lower_bound"],
            "pair_chord_lower_decimal": pair_chords["lower_decimal"],
            "independent_absolute_halfwidth_each_of_mu_eta_ReIm_kappaL_ReIm_kappaR_zeta": str(weak_width),
            "weak_halfwidth_decimal": float(weak_width), "independent_carrier_mass_halfwidth": str(mass_width),
            "mass_halfwidth_decimal": float(mass_width), "symbol_mass_Lipschitz_upper": str(mass_lipschitz),
            "root_count_throughout_box": 10, "unordered_pair_count": 55}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("-o", "--output", type=Path)
    args = parser.parse_args()
    encoded = json.dumps(robust(args.input, args.certificate), indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
