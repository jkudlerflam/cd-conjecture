"""Check all rounded trace endpoints on the physical Cayley polynomial."""
import argparse
from copy import deepcopy
from decimal import Decimal, ROUND_FLOOR
import json
from pathlib import Path

from lift import certify, ctx, scan


def physical(row):
    mu,eta,left,right=row["controls"]
    return {"n":8,"mass":row["mass"],"mu":mu,"eta":eta,
            "kappaL":[left,"0"],"kappaR":[right,"0"]}


def check(five,stationary):
    records=[]
    for document in (five,stationary):
        for row in document["refined"]:
            point=physical(row)
            obs=certify(point,128)
            speed=obs["minimum_abs_cell_velocity_lower_bound"]
            coeffs=list(map(Decimal,row["quotient_coefficients_low_to_high"]))
            remaining=[complex(float(x),float(y)) for x,y in row["remaining_cosine_roots"]]
            entry={"target":document["target"],"mass":point["mass"],
                   "reciprocal_point_count":obs["real_fermi_points"],
                   "left_and_right":[obs["left_movers"],obs["right_movers"]],
                   "min_abs_cell_speed":speed,
                   "quotient_constant_to_sum_nonconstant_magnitudes":
                       str(abs(coeffs[0])/sum(map(abs,coeffs[1:]))),
                   "min_extra_cosine_modulus":min(map(abs,remaining))}
            if obs["real_fermi_points"]>=10:
                exponent=-int(Decimal(speed).log10().to_integral_value(rounding=ROUND_FLOOR))
                lift=scan(point,range(exponent-2,exponent+3),["1","3","6"],["kappaL","kappaR"])
                if lift["valid_lifts"]:
                    best=lift["valid_lifts"][0]
                    chiral=deepcopy(point)
                    chiral[best["side"]][1]=best["phase"]
                    entry["chiral"]={"point":chiral,"check":best,"tested":lift["tested"]}
            records.append(entry)
    return records


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("five",type=Path)
    p.add_argument("stationary",type=Path)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    ctx.prec=512
    result=check(json.loads(args.five.read_text()),json.loads(args.stationary.read_text()))
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    for r in result:
        print(r["mass"][:13],r["reciprocal_point_count"],r["min_abs_cell_speed"],
              (r.get("chiral") or {}).get("check"),flush=True)
