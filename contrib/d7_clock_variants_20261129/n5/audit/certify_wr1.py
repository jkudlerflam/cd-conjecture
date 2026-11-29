"""Certify an unbiased n=5 symbol with one extra physical WR1 projector.

The exact path solver and two-chart root enclosures are Team A's routines.
This wrapper adds the literal projector, its cubic-clock error and the
seven-control point, and compares the zeta=0 calibration with Team A's
archived result. All numeric inputs inside JSON are interpreted exactly.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[2]
TEAM_A = CONTRIB / "d7_larger_n_20261129" / "audit"
sys.path.insert(0, str(TEAM_A))
from algebraic_n5 import (coefficient_enclosures, cubic_clock, isolate_chart, next_highest_harmonic,
                          residual_pair, strict_sign)
from certify import add_band_inertias, summary_roots
from physical import carrier_hopping, gaussian_det, onsite_matrix


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def full_fock_profiles():
    # Numerators of the clock probabilities in Q[t]/(t^3+t^2-2t-1),
    # in ascending powers of t. The common denominator is 14.
    half = [(2, -1, 0), (4, 0, -1), (1, 1, 1)]
    clock = half + half[::-1]
    zero = (0, 0, 0)
    def weight(indices):
        a = zero
        for j in indices:
            a = plus(a, clock[j])
        return a
    assert weight(range(6)) == (14, 0, 0)
    left = [weight(range(i + 1, 6)) for i in range(5)]
    ll = [weight(range(i + 2, 6)) for i in range(4)]
    rr = [weight(range(i + 1)) for i in range(4)]
    configs = list(product((0, 1), repeat=5))
    literal = {key: {} for key in ("N", "NL", "WR1", "LL directed", "RR directed")}
    expected = {key: {} for key in literal}
    def add_entry(table, name, row, col, value):
        old = table[name].get((row, col), zero)
        table[name][row, col] = plus(old, value)
    for bits in configs:
        for head in range(6):
            word = [f"L{x}" for x in bits[:head]] + ["W"] + [f"R{x}" for x in bits[head:]]
            for s in word:
                if s in ("L1", "R1"):
                    add_entry(literal, "N", bits, bits, clock[head])
                if s == "L1":
                    add_entry(literal, "NL", bits, bits, clock[head])
            for j in range(5):
                pair = word[j:j + 2]
                if pair == ["W", "R1"]:
                    add_entry(literal, "WR1", bits, bits, clock[head])
                for side in ("L", "R"):
                    if pair == [side + "0", side + "1"]:
                        out = word[:j] + pair[::-1] + word[j + 2:]
                        payload = tuple(int(s[1]) for s in out if s != "W")
                        add_entry(literal, side * 2 + " directed", payload, bits, clock[head])
        for i in range(5):
            if bits[i]:
                for name, c in (("N", (14, 0, 0)), ("NL", left[i]), ("WR1", clock[i])):
                    add_entry(expected, name, bits, bits, c)
            if i < 4 and bits[i:i + 2] == (0, 1):
                row = bits[:i] + (1, 0) + bits[i + 2:]
                # c_i^dagger c_(i+1) has positive coefficient on every spectator word.
                for name, c in (("LL directed", ll[i]), ("RR directed", rr[i])):
                    add_entry(expected, name, row, bits, c)
    assert literal == expected
    return {"clock_denominator": 14, "ascending_clock_numerators": clock,
            "NL_profile_numerators": left, "WR1_profile_numerators": clock[:5],
            "LL_profile_numerators": ll, "RR_profile_numerators": rr,
            "physical_one_cell_words": 192, "payload_dimension": 32,
            "matched_matrix_entries_per_directed_operator": {key: len(value) for key, value in literal.items()}}


def controls(data):
    if data["n"] != 5:
        raise ValueError("This certificate uses the n=5 six-vertex clock.")
    return (F(data["mass"]), F(data["mu"]), F(data["eta"]), tuple(map(F, data["kappaL"])),
            tuple(map(F, data["kappaR"])), F(data.get("zeta", 0)))


def matrices(data, clock_bits):
    mass, mu, eta, kl, kr, zeta = controls(data)
    weights, rbox, ew = cubic_clock(clock_bits)
    assert mass > 0 and mass ** 2 > 2 + rbox[1], "Require a positive physical Delta."
    t = carrier_hopping(5, mass)
    m = onsite_matrix(weights, mu, eta, kl, kr)
    for i in range(5):
        m[i][i] = (m[i][i][0] + zeta * weights[i], F(0))
    # The extra diagonal contains one clock probability per row. The older
    # profiles are sums of at most six and each row has at most two swaps.
    err = ew * (abs(zeta) + 6 * (abs(eta) + 2 * sum(abs(v) for v in kl + kr)))
    return t, m, rbox, err


def certify(data, clock_bits, root_bits):
    t, m, rbox, err = matrices(data, clock_bits)
    p, c = coefficient_enclosures(t, m, err, clock_bits - 32)
    assert strict_sign(p[-1]), "The Cayley projective endpoint was not separated."
    boxes, audits = [], {}
    for chart, coefficients in (("tan", p), ("cot", p[::-1])):
        roots, audits[chart] = isolate_chart(coefficients, root_bits)
        boxes.extend((chart, a, b) for a, b in roots)
    summary = summary_roots(boxes, p, c)
    add_band_inertias(summary, t, m, err)
    if len(boxes) == 8:
        summary["residual_complex_pair"] = residual_pair(p, boxes)
    det_t, im = gaussian_det([[(v, 0) for v in row] for row in t])
    assert im == 0 and det_t
    return {"physical_controls": dict(data, zeta=str(controls(data)[-1])),
            "scope": "Unbiased n=5 leading coefficient with physical WR1 projector; orthonormal cell momentum",
            "literal_Fock_projection": full_fock_profiles(), "clock_bits": clock_bits, "root_bits": root_bits,
            "cubic_root_bounds": list(map(str, rbox)), "onsite_operator_error": str(err),
            "T": [list(map(str, row)) for row in t], "det_T": str(det_t),
            "polynomial_enclosures_ascending": [list(map(str, item)) for item in p],
            "cofactor_enclosures_ascending": [list(map(str, item)) for item in c],
            "finite_nonreal_degree": 10 - len(boxes), "simple_real_momenta": len(boxes),
            "chart_cover": audits, **summary, "next_highest_harmonic": next_highest_harmonic(t, m, err),
            "source_sha256": {str(p.relative_to(CONTRIB)): file_hash(p) for p in [
                Path(__file__).resolve(), *(TEAM_A / name for name in ("physical.py", "certify.py", "algebraic_n5.py"))]}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("input", type=Path, nargs="?")
    group.add_argument("--calibrate", action="store_true")
    parser.add_argument("--output", "-o", type=Path)
    parser.add_argument("--clock-bits", type=int, default=320)
    parser.add_argument("--root-bits", type=int, default=80)
    args = parser.parse_args()
    source = TEAM_A / "input_n5_eight.json" if args.calibrate else args.input
    data = json.loads(source.read_text(), parse_float=str)
    result = certify(data, args.clock_bits, args.root_bits)
    result["input_sha256"] = file_hash(source)
    if args.calibrate:
        archive = TEAM_A / "certificate_n5_eight.json"
        expected = json.loads(archive.read_text())
        same_precision = (args.clock_bits, args.root_bits) == (expected["clock_bits"], expected["root_bits"])
        direct = ["simple_real_momenta", "finite_nonreal_degree", "T"]
        if same_precision:
            direct.extend(["roots", "root_chord", "pair_product_chord"])
        assert all(json.loads(json.dumps(result[key])) == expected[key] for key in direct)
        for actual, reference in zip(result["roots"], expected["roots"]):
            lo, hi = map(F, actual["bracket"])
            a, b = map(F, reference["bracket"])
            assert actual["chart"] == reference["chart"] and max(lo, a) <= min(hi, b)
        assert result["simple_real_momenta"] == 8 and result["finite_nonreal_degree"] == 2
        result["calibration"] = {"compared_fields": direct, "source_reference_sha256": file_hash(archive),
                                 "compared_at_reference_precision": same_precision}
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
