"""Refine the proved coarse rectangle, including either one-phase axis."""
import argparse
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path

from flint import ctx

from phase_bound import cayley_maps, cover
from phase_plane import center, phase_terms
from certify import certify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).with_name("phase_bound.json")
    parser.add_argument("--coarse",type=Path,default=default)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    coarse = json.loads(args.coarse.read_text())
    assert coarse["published_background_with_two_free_imaginary_swaps"] == center()
    assert set(coarse["projective_charts"]) == {"center","left","right"}
    ctx.prec = coarse["bits"]
    terms = phase_terms(center())
    tables = [[(a,b,v) for (r,a,b),v in terms.items() if r == j] for j in range(8)]
    maps = cayley_maps()
    ul = Fraction(coarse["retained_abs_Im_kappaL_at_most"])
    ur = Fraction(coarse["retained_abs_Im_kappaR_at_most"])
    left,right,right_only,left_only = map(Fraction,("4.96e-9","2.75e-8","4.19e-9",".894e-9"))
    assert 0 < left < ul and 0 < right < ur
    none = (Fraction(-1),Fraction(-1))
    charts = {"both_left_strip":(left,ul,-ur,ur),
              "both_right_positive":(0,left,right,ur),
              "both_right_negative":(0,left,-ur,-right),
              "right_axis":(0,0,right_only,ur),
              "left_axis":(left_only,ul,0,0)}
    checks={}
    for name, bounds in charts.items():
        checks[name] = cover(tables,maps,"center",tuple(map(Fraction,bounds)),none,
                             78,8,ur)
    # Exact decimal witnesses establish an upper bound for the best
    # obtainable spread, even if the best nondegenerate point is a limit.
    witnesses=[]
    for l,r in [("4.956e-9","-2.74415e-8"),("0","4.189e-9"),("0.893e-9","0")]:
        data = center()
        data["kappaL"][1], data["kappaR"][1] = l,r
        report = certify(data,112)
        assert report["real_fermi_points"] == 10 and report["all_pair_sums_distinct"]
        witnesses.append({"Im_kappaL":l,"Im_kappaR":r,
                          "minimum_abs_cell_velocity_lower":report["minimum_abs_cell_velocity_lower_bound"],
                          "minimum_pair_chord_lower":report["minimum_pair_sum_chord_lower_bound"]})
    largest = Fraction(abs(Decimal(center()["mu"])))
    result = {"coarse_certificate":args.coarse.name,"bits":ctx.prec,
              "phase_ceiling_hypothesis":"at least ten unit roots counted with multiplicity",
              "necessary_abs_Im_kappaL_strict_upper":"4.96e-9",
              "necessary_abs_Im_kappaR_strict_upper":"2.75e-8",
              "necessary_abs_Im_kappaL_strict_upper_if_R_real":".894e-9",
              "necessary_abs_Im_kappaR_strict_upper_if_L_real":"4.19e-9",
              "spread_hypothesis":"ten simple roots and all 55 unordered sums distinct; "
                                  "the reciprocal origin violates the second condition",
              "weak_quadrature_spread_infimum_rational_bounds":[str(largest/left),
                                                        str(largest/Fraction("4.956e-9"))],
              "imaginary_harmonic_derivatives_over_real_F5_at_origin":{
                  str(j):[(terms[j,a,b]/terms[5,0,0]).str(12)
                           for a,b in ((1,0),(0,1))] for j in (1,2,3)},
              "angular_subdivision_depth":8,"subrectangles_and_axes":checks,
              "witnesses_at_fixed_real_controls":witnesses}
    encoded = json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded,end="")


if __name__ == "__main__":
    main()
