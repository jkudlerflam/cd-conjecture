"""Cover the nearest tied real backgrounds and a neighborhood of imaginary-only swaps."""
import argparse
from decimal import Decimal
import json
from pathlib import Path
from deletion import OLD, check_physical, cover, ctx, harmonics, parameter_rows


def centers(original):
    u_r, eta = Decimal(original["mu"]), Decimal(original["eta"])
    base = [u_r+eta, u_r, Decimal(original["kappaL"][0]), Decimal(original["kappaR"][0])]
    for i, group in ((0, "fields"), (2, "real_swaps")):
        for sign, relation in ((1, "equal"), (-1, "opposite")):
            center = base.copy()
            value = (base[i] + sign*base[i+1]) / 2
            center[i] = value
            center[i+1] = sign*value
            yield relation + "_" + group, list(map(str, center)), "0.001"
    yield "imaginary_only_center", ["0"]*4, "0.000001"


def check():
    ctx.prec = 256
    original = json.loads((OLD / "witnesses/five_modes.json").read_text())
    rows = harmonics(original["mass"])
    report = dict(mass=original["mass"], precision_bits=ctx.prec,
                  independent_grid_determinant_checks=check_physical(rows, original["mass"]),
                  coordinates=["uL", "uR", "Re kappaL", "Re kappaR"],
                  imaginary_exchanges="entire real plane", cases={})
    for name, center, radius in centers(original):
        coeffs = parameter_rows(rows, center, [radius]*4, [4, 5])
        charts = {chart:cover(coeffs, i, [4, 5], 44)
                  for i, chart in ((-1, "central"), (0, "dominant_imag_L"), (1, "dominant_imag_R"))}
        if not all(r.get("covered_fraction") == "1" for r in charts.values()):
            raise ArithmeticError(f"unresolved at {name}")
        report["cases"][name] = dict(center=center, independent_real_halfwidth=radius,
                                    charts=charts, excludes_ten_unit_roots_counting_multiplicity=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.write_text(json.dumps(check(), indent=2) + "\n")
