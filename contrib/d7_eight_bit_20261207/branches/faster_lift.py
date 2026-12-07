"""Shorten and split the faster, sizable-gap five-pair branch.

Use two cosine shapes at the lower-mass T4-center source. A 5-by-2
linear response selects the imaginary exchange direction at each rounded
point. Every listed result is subsequently checked at the literal controls.
"""
import argparse
from copy import deepcopy
from decimal import Decimal, getcontext
import json
from pathlib import Path

import numpy as np
from flint import acb, acb_mat

from lift import certify, ctx
from certify import physical_matrices
from refine import A, PhysicalFit, cheb_nodes, num
from shorten import rounded, source


def derivative(h,g):
    value=acb(0)
    for j in range(h.ncols()):
        a=acb_mat(h)
        for i in range(h.nrows()):
            a[i,j]=g[i,j]
        value+=a.det()
    return value.real


def responses(point, report):
    m,t=physical_matrices(point)
    generators=[]
    for side in ("kappaL","kappaR"):
        d=deepcopy(point)
        d[side][1]="1"
        generators.append(physical_matrices(d)[0]-m)
    rows=[]
    for r in report["points_in_increasing_chart_momentum"]:
        k=A(r["k_cell"])
        if not k>0:
            continue
        z=acb(k.cos(),k.sin())
        h=m+z*t+z.conjugate()*t.transpose()
        dk=derivative(h,acb(0,1)*(z*t-z.conjugate()*t.transpose()))
        rows.append([float(-derivative(h,g)/dk) for g in generators])
    return np.array(rows)


def select(seed, min_chord):
    choices={"T5":[num(v,60) for v in cheb_nodes(5)],
             "unequal":["0.934","0.566","0.047","-0.521","-0.948"]}
    shapes=[]
    accepted=[]
    for label,nodes in choices.items():
        base=PhysicalFit(nodes).solve(seed["mass"],seed["controls"])
        summary={"shape":label,"fitted_mass":base["mass"],"signed_responses_computed":0,
                 "phase_choices_evaluated":0}
        shapes.append(summary)
        four=[x for i,x in enumerate(nodes) if i!=2]
        for precision in [7,9,11]:
            mass=str(rounded(base["mass"],precision))
            model=PhysicalFit(four,A(mass))
            fit=model.solve(mass,base["controls"])
            for digits in [11,13,15]:
                real=source(mass,fit["controls"],digits,"0")
                obs=certify(real,104)
                if obs["real_fermi_points"]!=10:
                    continue
                g=responses(real,obs)
                _,_,sv=np.linalg.svd(g,full_matrices=False)
                singular=sv[-1,:]/max(abs(sv[-1,:]))
                # Round the relative direction before choosing its amplitude.
                singular=np.array([float(format(x,".5g")) for x in singular])
                single=np.eye(2)[np.argmin(np.max(abs(g),axis=0))]
                summary["signed_responses_computed"]+=1
                for direction in (single,singular):
                    response=max(abs(g@direction))
                    for desired in [.018,.055,.12]:
                        phases=[format(x*desired/response,".5g") for x in direction]
                        d=deepcopy(real)
                        d["kappaL"][1],d["kappaR"][1]=phases
                        c=certify(d,104)
                        summary["phase_choices_evaluated"]+=1
                        if c["real_fermi_points"]!=10 or not c["all_pair_sums_distinct"]:
                            continue
                        chord=c["minimum_pair_sum_chord_lower_bound"]
                        speed=c["minimum_abs_cell_velocity_lower_bound"]
                        if float(chord)<min_chord:
                            continue
                        accepted.append({"mass":mass,"shape":label,"real_digits":digits,
                                         "point":d,"chord":chord,"speed":speed,
                                         "target_linear_shift":desired})
    accepted.sort(key=lambda a:float(a["speed"]),reverse=True)
    return {"tested_shapes":shapes,"chord_floor":min_chord,"qualifying":len(accepted),
            "fastest":accepted[0] if accepted else None}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("trace_five",type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--best",required=True,type=Path)
    p.add_argument("--min-chord",type=float,default=.001)
    args=p.parse_args()
    getcontext().prec=80
    ctx.prec=512
    seeds=json.loads(args.trace_five.read_text())["refined"]
    result=select(min(seeds,key=lambda p:float(p["mass"])),args.min_chord)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    if result["fastest"]:
        args.best.write_text(json.dumps(result["fastest"]["point"],indent=2)+"\n")
    print(result)
