"""Table of iDMRG runs: per chi S, xi_0, xi_1, xi_2; FES c from the last two chi (S vs ln xi_0); control = same band V=0."""
import json, glob, sys
import numpy as np
rows = {}
for f in sorted(glob.glob("data/idmrg_*.json")):
    d = json.load(open(f))
    rows[(d["F"], d["var"], d["V"])] = d
def fes(runs):
    if len(runs) < 2: return float("nan")
    a, b = runs[-2], runs[-1]
    return 6*(b["S"]-a["S"])/np.log(b["xi"]["0"][0]/a["xi"]["0"][0])
for (F, var, V), d in sorted(rows.items()):
    r = d["runs"]
    print(f"F={F} {var:6s} V={V:+.2f}  c_FES(last2)={fes(r):.2f}  " + "  ".join(
        f"chi{x['chi']}: S={x['S']:.3f} xi=({x['xi']['0'][0]:.1f},{x['xi']['1'][0]:.1f},{x['xi']['2'][0]:.1f})" for x in r))
