"""A second six-bit WR1 certificate using only rational interval arithmetic.

The carrier solve is an exact row-transfer recurrence. Exact interpolation
of rational centres plus outward bounds encloses the determinant and its
cofactor. The two half-angle charts isolate every real momentum.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]
SIX = CONTRIB/"d7_larger_n_20261129"/"audit"
sys.path.insert(0, str(SIX))
from algebraic_n5 import coefficient_enclosures, isolate_chart, strict_sign
from algebraic_n6 import clock, rounded_hopping
from certify import add_band_inertias, summary_roots
from physical import onsite_matrix


def decimal_down(lo, digits=30):
    return str(F((lo*10**digits)//1, 10**digits))


def check(path, bits, root_bits):
    data = json.loads(path.read_text())
    assert data["n"] == 6
    mass, mu, eta, zeta = (F(data[key]) for key in ("mass", "mu", "eta", "zeta"))
    kl, kr = [list(map(F, data[k])) for k in ("kappaL", "kappaR")]
    weights, (lo, hi), ew = clock(bits)
    assert mass > 0 and mass*mass > 2+hi
    t, terr, neumann = rounded_hopping(6, mass, bits)
    m = onsite_matrix(weights, mu, eta, kl, kr)
    for i in range(6):
        m[i][i] = (m[i][i][0]+zeta*weights[i], F(0))
    error = 2*terr + ew*(7*(abs(eta)+2*sum(abs(v) for v in kl+kr)) + abs(zeta))
    p, c = coefficient_enclosures(t, m, error, bits-32)
    assert strict_sign(p[-1])
    boxes, covers = [], {}
    for chart, coeff in (("tan", p), ("cot", p[::-1])):
        roots, cover = isolate_chart(coeff, root_bits)
        covers[chart] = cover
        boxes += [(chart, a, b) for a, b in roots]
    answer = summary_roots(boxes, p, c)
    add_band_inertias(answer, t, m, error)
    reciprocal = not kl[1] and not kr[1]
    roots = answer["roots"]
    lower = min(min(abs(F(v)) for v in pt["physical_slope_interval"]) for pt in roots)
    root_chord = F(answer["root_chord"]["lower_bound"])
    pair_chord = F(0) if reciprocal else F(answer["pair_product_chord"]["lower_bound"])
    files = [path, Path(__file__).resolve(), *(SIX/f for f in
             ("physical.py", "certify.py", "algebraic_n5.py", "algebraic_n6.py"))]
    return {"source_sha256": {str(f.relative_to(CONTRIB)): sha256(f.read_bytes()).hexdigest() for f in files},
            "physical_controls": data, "clock_bits": bits, "root_bits": root_bits,
            "sqrt2_enclosure": [str(lo), str(hi)], "T_invertibility_neumann_factor": str(neumann),
            "centre_total_operator_error_upper": str(error), "Fermi_points": len(roots), "covers": covers,
            "minimum_abs_cell_slope_above": decimal_down(lower, 40),
            "minimum_root_chord_above": decimal_down(root_chord),
            "minimum_pair_chord_lower": decimal_down(pair_chord),
            "all_unordered_pair_products": answer["unordered_pairs"],
            "roots": [{"chart": pt["chart"], "bracket": pt["bracket"], "inertia": pt["band_inertia"],
                       "velocity_bounds": [pt["physical_slope_interval"][i] for i in (0, 1)]}
                      for pt in roots]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--bits", type=int, default=384)
    p.add_argument("--root-bits", type=int, default=88)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    encoded = json.dumps(check(args.input.resolve(), args.bits, args.root_bits), indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
