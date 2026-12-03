"""Recheck both published six-bit witnesses and their seven-bit transfers."""
from pathlib import Path
import json

from flint import ctx

from certify import certify
from harmonic_test import harmonic_test


def main():
    ctx.prec = 768
    prior = Path(__file__).resolve().parents[2] / "d7_larger_n_20261129" / "audit"
    rows = []
    for fname in ("input_n6_chiral.json", "input_n6_high_mass.json"):
        source = json.loads((prior / fname).read_text())
        for n in (6, 7):
            data = {**source, "n": n}
            result = certify(data)
            violations = harmonic_test(data)
            if n == 6:
                assert result["real_fermi_points"] == 10
                assert result["unordered_pair_sums_including_doubles"] == 55
                assert result["all_pair_sums_distinct"] and not violations
            else:
                assert result["real_fermi_points"] == 0
                assert violations
            rows.append({"published_input": fname, "payload_bits": n,
                         "real_fermi_points": result["real_fermi_points"],
                         "unordered_pair_sums": result["unordered_pair_sums_including_doubles"],
                         "minimum_chord_lower_bound": result["minimum_pair_sum_chord_lower_bound"],
                         "minimum_abs_cell_velocity_lower_bound": result["minimum_abs_cell_velocity_lower_bound"],
                         "harmonic_violations_for_at_least_2n_minus_2_unit_roots": violations})
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
