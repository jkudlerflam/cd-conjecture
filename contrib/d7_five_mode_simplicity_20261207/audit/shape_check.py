"""Replay the ±0.0002 physical neighborhood and check its Laurent tables at corners."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx

from stability import CONTRIB, center_data, fourier, roots_of_unity, scalar
from phase_check import coefficients

TEAM=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(TEAM/"quantized"))
from shape_bound import axis_cover, component_screen, cover
from deletion import harmonics


def corners(d,r):
    _,bg,t,_=center_data(d)
    centers=[F(d["mu"])+F(d["eta"]),F(d["mu"]),F(d["kappaL"][0]),F(d["kappaR"][0])]
    phases=[(F("1.3e-6"),-F("7e-6")),(-F(3,8),F(1,16))]
    rows=harmonics(d["mass"])
    z=roots_of_unity(15)
    max_error=arb(0)
    tests=0
    for signs in product((-1,1),repeat=4):
        reals=[a+b*r for a,b in zip(centers,signs)]
        for l,rr in phases:
            x=list(map(scalar,[*reals,l,rr]))
            m=sum((g*x[i] for i,g in enumerate(bg[j] for j in (0,1,2,4,3,5))),t*0)
            direct=fourier([(m+p*t+p.conjugate()*t.transpose()).det() for p in z],z)
            for q,table in enumerate(rows):
                expected=acb(0)
                for ex,c in table.items():
                    h=c
                    for power,v in zip(ex,x):
                        h*=v**power
                    expected+=acb(0,h) if sum(ex[4:])%2 else h
                residual=expected-direct[q]
                assert residual.contains(0)
                max_error=max(max_error,abs(residual).upper())
                tests+=1
    assert max_error<scalar(F("1e-70"))
    return dict(real_corners=16,phase_choices_per_corner=2,independent_angular_samples=15,
                Fourier_coefficients_checked=tests,absolute_residual_upper=max_error.str(14))


def run():
    source=CONTRIB/"d7_seven_bit_retuning_20261203"/"witnesses"/"five_modes.json"
    d=json.loads(source.read_text())
    d["kappaR"][1]="0"
    r=F(".0002")
    tables=coefficients(d,r)
    domain=tuple(map(F,(0,1,-1,1)))
    limits=[F("1.3e-6"),F("7e-6")]
    singles=[F("2.5e-7"),F("1.3e-6")]
    global_charts={tag:cover(tables,None,tag,domain,limits,110,0,F(0),coefficient_screen=component_screen)
                   for tag in ("left","right","center")}
    axes=[axis_cover(tables,i,x,y) for i,(x,y) in enumerate(zip(singles,limits))]
    worst=max(min(limits),*singles)
    floor=(abs(F(d["mu"]))-r)/worst
    assert floor==F("242164.382")
    return dict(corner_validation=corners(d,r),proof_data={
        "coefficient_method":"Laurent subset determinant expanded directly in 4 centered real displacements and 2 phases",
        "phase_cover_implementation":"quantized/shape_bound.py and phases/phase_bound.py",
        "mass":d["mass"],"literal_real_halfwidth":str(r),
        "projective_leaf_totals":{k:sum(v["leaves_by_test"].values()) for k,v in global_charts.items()},
        "any_ten_necessary_two_phase_bounds":list(map(str,limits)),
        "one_phase_axes":axes,"nonresonant_55_product_weak_real_spread_lower":str(floor)})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    ctx.prec=320
    txt=json.dumps(run(),indent=2)+"\n"
    if args.output:
        args.output.write_text(txt)
    else:
        print(txt,end="")
