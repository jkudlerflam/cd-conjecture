"""Shorten an ordinary-gap real background using the two literal physical fields.

Round the mass first, refit four cosines, then round the L1 and R1 fields
and both real swaps to a common significant-digit count. Every retained
decimal tuple is checked with the full physical interval determinant.
"""
import argparse
from decimal import Decimal, getcontext
import json
from pathlib import Path

from refine import A, PhysicalFit, cheb_nodes, ctx, num
from lift import certify


def rounded(x,digits):
    return Decimal(format(Decimal(x),f".{digits}g")).normalize()


def source(mass, values, digits, phase):
    mu,eta,left,right=map(Decimal,values)
    field_r=rounded(mu,digits)
    field_l=rounded(mu+eta,digits)
    return {"n":8,"mass":mass,"mu":str(field_r),"eta":str(field_l-field_r),
            "kappaL":[str(rounded(left,digits)),"0"],
            "kappaR":[str(rounded(right,digits)),phase]}


def score(point):
    values=[point["mass"],point["mu"], str(Decimal(point["mu"])+Decimal(point["eta"])),
            point["kappaL"][0],point["kappaR"][0],point["kappaR"][1]]
    return sum(len(Decimal(v).normalize().as_tuple().digits) for v in values)


def shorten(data, phases):
    controls=[data["mu"],data["eta"],data["kappaL"][0],data["kappaR"][0]]
    nodes=[num(v) for i,v in enumerate(cheb_nodes(5)) if i!=2]
    records=[]
    best=None
    for mass_digits in range(3,13):
        mass=str(rounded(data["mass"],mass_digits))
        model=PhysicalFit(nodes,A(mass))
        try:
            fit=model.solve(mass,controls)
        except (ValueError,ArithmeticError,ZeroDivisionError):
            records.append({"mass":mass,"refitted":False})
            continue
        vals=fit["controls"]
        real=source(mass,vals,35,"0")
        real_count=certify(real,80)["real_fermi_points"]
        row={"mass":mass,"refitted":True,"reciprocal_points":real_count}
        records.append(row)
        if real_count<10:
            continue
        passes=[]
        for digits in range(7,18):
            for phase in phases:
                point=source(mass,vals,digits,phase)
                check=certify(point,96)
                if check["real_fermi_points"]<10 or not check["all_pair_sums_distinct"]:
                    continue
                chord=check["minimum_pair_sum_chord_lower_bound"]
                speed=check["minimum_abs_cell_velocity_lower_bound"]
                passes.append({"digits":digits,"phase":phase,"points":check["real_fermi_points"],
                               "chord":chord,"speed":speed})
                key=(-check["real_fermi_points"],score(point),-float(chord))
                if float(chord)>3e-4 and (best is None or key<best[0]):
                    best=(key,point,passes[-1])
        if passes:
            row["minimum_digits_retaining_ten"]=min(v["digits"] for v in passes)
            row["maximum_chord"]=max(float(v["chord"]) for v in passes)
    return {"mass_trials":records,"phase_trials":phases,"selection_chord_floor":".0003",
            "best":None if best is None else {"point":best[1], "check":best[2],
                                                "total_significant_digits":best[0][1]}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--phases",nargs="+",default=["2e-16","5e-16","8e-16","1e-15"])
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--best",type=Path)
    args=p.parse_args()
    getcontext().prec=90
    ctx.prec=384
    res=shorten(json.loads(args.input.read_text()),args.phases)
    args.output.write_text(json.dumps(res,indent=2)+"\n")
    if args.best and res["best"]:
        args.best.write_text(json.dumps(res["best"]["point"],indent=2)+"\n")
    print(res["best"])
