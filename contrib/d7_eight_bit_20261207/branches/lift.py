"""Check single imaginary swaps on an eight-bit reciprocal source and rank ten-point lifts."""
import argparse
from copy import deepcopy
from decimal import Decimal
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "d7_seven_bit_retuning_20261203" / "certificate"))
from certify import certify, ctx


def scan(data, exponents, factors, sites):
    kept = []
    tested = 0
    highest = 0
    for side in sites:
        for exp in exponents:
            for factor in factors:
                point = deepcopy(data)
                phase = str(Decimal(str(factor)).scaleb(-exp))
                point[side][1] = phase
                result = certify(point, 112)
                count = result["real_fermi_points"]
                tested += 1
                highest = max(highest,count)
                if count >= 10 and result["all_pair_sums_distinct"]:
                    kept.append({"side": side, "phase": phase, "count":count,
                                 "speed": result["minimum_abs_cell_velocity_lower_bound"],
                                 "chord": result["minimum_pair_sum_chord_lower_bound"]})
    kept.sort(key=lambda v: (v["count"], Decimal(v["chord"])), reverse=True)
    return {"tested": tested, "highest_root_count": highest, "valid_lifts": kept}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--best",type=Path)
    p.add_argument("--exponents",nargs="+",type=int,required=True)
    p.add_argument("--factors",nargs="+",default=["1"])
    p.add_argument("--sites",nargs="+",choices=("kappaL","kappaR"),default=["kappaL","kappaR"])
    p.add_argument("--bits",type=int,default=512)
    args=p.parse_args()
    ctx.prec=args.bits
    data=json.loads(args.input.read_text())
    result=scan(data,args.exponents,args.factors,args.sites)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    if result["valid_lifts"]:
        best=result["valid_lifts"][0]
        print(best)
        if args.best:
            data[best["side"]][1]=best["phase"]
            args.best.write_text(json.dumps(data,indent=2)+"\n")
