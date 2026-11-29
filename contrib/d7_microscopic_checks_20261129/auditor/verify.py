"""Compare the fetched independent spectral and physical/rational reconstructions."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text())


def keyed(rows, g):
    return next(row for row in rows if F(str(row["g"])) == F(str(g)))


def verify(base):
    sparse = read(base/"data/conversion/finite_conversion.json")
    spec = read(base/"data/spectral/spectral_audit.json")
    rows = []
    for s in spec["rows"]:
        r = keyed(sparse["rows"], s["g"])
        b = s["bloch"]
        dr = max(abs(x-y) for left, right in zip(s["delta_one_body"], r["delta_one_body"]["real"])
                 for x, y in zip(left, right))
        assert all(x == 0 for row in r["delta_one_body"]["imag"] for x in row)
        assert len(r["roots"]) == len(b["roots"])
        dk = max(abs(x-y["k"]) for x,y in zip(r["roots"], b["roots"]))
        dv = max(abs(x-y["slope"]) for x,y in zip(r["slopes"], b["roots"]))
        chord = abs(r["pair_chord"]-b["pair_chord"])
        op = abs(r["nonquadratic_norm"]-s["nonquadratic_norm"])
        assert dr < 5e-16 and op < 5e-16 and dk < 3e-11 and dv < 3e-16 and chord < 1e-10
        rows.append(dict(g=s["g"], roots=len(b["roots"]), max_delta_one_body_difference=dr,
                         nonquadratic_norm_difference=op, max_momentum_difference=dk,
                         max_slope_difference=dv, pair_chord_difference=chord))
    rational = next(c for c in read(base/"finite/rational_results.json")["cases"] if c["n"] == 4)
    spectrum = read(base/"data/four_spectral/n4_spectral.json")
    n4 = []
    for s in spectrum["rows"]:
        g = s["g"]
        theory = keyed(rational["rows"], g)
        b = s["result"]
        assert b["root_count"] == theory["certified_real_root_count"]
        assert b["sturm_real_roots"] == b["root_count"] and b["gcd_degree"] == 0
        assert s["entry_precision_drift"] < 3e-26
        for numeric, exact in zip(b["tangent_boxes"], theory["t_boxes"]):
            lo, hi = map(F, numeric)
            a, z = map(F, exact)
            assert a < lo < hi < z
        dks = [abs(a-z) for a,z in zip(b["momentum"], theory["root_k_truncated_approx"])]
        dvs = [abs(a-z) for a,z in zip(b["speed_midpoints"], theory["eigenvalue_slopes_truncated_approx"])]
        assert max(dks, default=0.) < 2e-14 and max(dvs, default=0.) < 1e-20
        n4.append(dict(g=g, roots=b["root_count"], max_momentum_difference=max(dks, default=None),
                       max_slope_difference=max(dvs, default=None),
                       rational_bloch_tail_upper=theory["bloch_tail_upper"],
                       high_low_precision_drift=s["entry_precision_drift"],
                       spectral_pair_chord=b["pair_chord_lower"] if b["root_count"] else None,
                       rational_pair_chord_lower=theory["minimum_pair_chord_lower_decimal"]))
    exact = read(base/"finite/retuned_n4_result.json")
    retuned = read(base/"data/retuned/retuned_spectral.json")["rows"][0]
    shift = retuned["result"]
    assert exact["original"]["certified_real_root_count"] == 0
    assert shift["root_count"] == exact["retuned"]["certified_real_root_count"] == 8
    assert F(exact["normalized_mu_shift"]) == F(1, 10**10)
    slopes = exact["certified_retuned_slopes"]["signed_intervals"]
    for speed, (a, b) in zip(shift["speed_midpoints"], slopes):
        assert F(a) < F(str(speed)) < F(b)
    physical = keyed(read(base/"data/four_full/full_conversion.json")["points"], retuned["g"])
    opnorm = physical["norm_nonquadratic_tau"]
    retune_summary = dict(g=retuned["g"], roots=shift["root_count"], signed_slopes=shift["speed_midpoints"],
                          every_signed_speed_inside_certified_interval=True,
                          max_momentum_difference=max(abs(a-b) for a,b in zip(
                              shift["momentum"], exact["retuned"]["root_k_truncated_approx"])),
                          spectral_pair_chord=shift["pair_chord_lower"],
                          rigorous_chord_lower=exact["retuned"]["minimum_pair_chord_lower_decimal"],
                          nonquadratic_fullFock_norm=opnorm,
                          norm_over_slowest_readout_speed=opnorm/shift["min_abs_speed_lower"])
    cooper = read(base/"data/cooper_audit/n6_cooper_audit.json")
    certified = read(base/"data/cooper_bounds/cooper_n6_interval.json")
    matrix = cooper["signed_vertex"]
    lower, upper = certified["signed_intervals_lower"], certified["signed_intervals_upper"]
    assert len(matrix) == len(lower) == len(upper) == 5
    assert all(len(row) == 5 for row in matrix)
    assert all(F(lower[i][j]) < F(matrix[i][j]) < F(upper[i][j])
               for i in range(5) for j in range(5))
    off = [(F(lower[i][j]), F(upper[i][j])) for i in range(5) for j in range(i+1,5)]
    assert all(lo > 0 for lo, hi in off)
    diff = max(abs(matrix[i][j]-float((F(lower[i][j])+F(upper[i][j]))/2))
               for i in range(5) for j in range(5))
    cooper_summary = dict(positive_transfer_pairs=len(off), signed_matrix_inside_all_25_enclosures=True,
                          minimum_lower=float(min(lo for lo,_ in off)),
                          maximum_upper=float(max(hi for _,hi in off)),
                          interval_midpoint_max_difference=diff,
                          literal_pair_kernel_max_difference=cooper["independent_literal_W_projection_error"],
                          charged_dimensions=cooper["charge_block_dimensions"])
    return dict(n3_full_payload_comparison=rows, n4_low_charge_comparison=n4,
                retuned_n4=retune_summary, reciprocal_n6=cooper_summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(verify(Path(__file__).resolve().parents[1]), indent=2)+"\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")
