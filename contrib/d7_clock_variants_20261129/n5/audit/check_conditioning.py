"""Recheck the field-response diagnostic at exact rational control centres.

The source solves four real constraints in validated boxes. Here direct
two-chart determinant counts use its rational centres, without imposing the
four roots. Transfer the trace bound across the source's solution box to
check the inferred fifth cosine on the exact four-constraint solution.
"""

from fractions import Fraction as F
import json
from pathlib import Path

from certify_wr1 import HERE, certify, file_hash, matrices
from physical import inverse


def main():
    source = HERE.parent / "conditioning" / "fixed_nodes.json"
    records = json.loads(source.read_text())["compensated_readout_checks_near_new_real_seed"]
    checks = []
    for record in records:
        p = [F(int(i), record["centre_decimal_denominator"]) for i in record["reciprocal_controls_45dp"]]
        point = {"n": 5, "mass": "2", "mu": str(p[0]), "eta": str(p[1]), "kappaL": [str(p[2]), "0"],
                 "kappaR": [str(p[3]), "0"], "zeta": record["fixed_zeta"]}
        full = certify(point, 320, 80)
        count = full["simple_real_momenta"]
        assert count == record["certified_simple_reciprocal_roots"]
        t, m, _, err = matrices(point, 192)
        ti = inverse(t)
        tr = sum(ti[i][j] * m[j][i][0] for i in range(5) for j in range(5))
        assert all(z[1] == 0 for row in m for z in row)
        ti_norm = max(sum(map(abs, row)) for row in ti + list(zip(*ti)))
        rad = F(record["certified_control_radius"])
        trace_error = F(5, 2) * ti_norm * (err + 4 * rad)
        lo, hi = -tr / 2 - trace_error, -tr / 2 + trace_error
        ref_lo, ref_hi = map(F, record["x5_certified_interval"])
        assert max(lo, ref_lo) <= min(hi, ref_hi) and hi - lo < F(1, 10 ** 18)
        if count == 10:
            assert -1 < lo < hi < 1
        else:
            assert count == 8 and (1 < lo or hi < -1)
        den = 10 ** 15
        bounds = [F((lo * den) // 1, den), -F((-hi * den) // 1, den)]
        checks.append({"readout_displacement": record["readout_displacement"],
                       "all_real_roots_at_rational_rounded_centres": count,
                       "fifth_cosine_on_source_contraction_box": list(map(str, bounds)),
                       "fifth_cosine_midpoint_decimal": float((hi + lo) / 2),
                       "source_interval_consistent": True})
    result = {"source_sha256": file_hash(source), "checker_sha256": file_hash(Path(__file__)),
              "scope": "Real reciprocal refits only, distinct from chiral pair separation test", "records": checks}
    (HERE / "conditioning_checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print([(r["readout_displacement"], r["all_real_roots_at_rational_rounded_centres"]) for r in checks])


if __name__ == "__main__":
    main()
