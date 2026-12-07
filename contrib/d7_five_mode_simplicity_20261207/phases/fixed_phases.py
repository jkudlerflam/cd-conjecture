"""Maximize an alternating-sign margin at fixed short physical phase inputs."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from real_refit import Symbol, center, certify, ctx


def alternate(f0, axes, k0, budget=20):
    k = k0.copy()
    harmonics = np.arange(8)
    factor = np.r_[1.,np.full(7,2.)]
    parity = (-1.)**np.arange(10)
    for _ in range(budget):
        v = parity[:,None]*factor*np.exp(1j*k[:,None]*harmonics)
        # Optimize four real harmonics and a common lower sign margin.
        fit = linprog([0,0,0,0,-1],A_ub=np.column_stack((-(v@axes).real,np.ones(10))),
                      b_ub=(v@f0).real,bounds=[(-60,60)]*4+[(None,None)],method="highs")
        if not fit.success:
            raise ArithmeticError(fit.message)
        x, margin = fit.x[:4], fit.x[-1]
        f = f0+axes@x
        # Cyclic Voronoi intervals around the current extrema. The
        # midpoint and each current angle are retained in the new grid.
        lo = (k + np.r_[k[-1]-2*np.pi,k[:-1]])/2
        hi = (k + np.r_[k[1:],k[0]+2*np.pi])/2
        panel = np.concatenate((np.linspace(lo,k,33),np.linspace(k,hi,33)[1:])).T
        values = parity[:,None]*np.real(np.exp(1j*panel[:,:,None]*harmonics)@(factor*f))
        new = panel[np.arange(10),np.argmax(values,axis=1)]
        if np.max(abs(new-k)) < 1e-8:
            break
        k = new
    return margin, f, k


def fit_point(model,f0,directions,scale,left,right,shift=False):
    f = f0+(float(left)*1e9)*directions[:,4]+(float(right)*1e9)*directions[:,5]
    origins = [-.10,0.,.10] if shift else [0.]
    origin = np.arange(10)*np.pi/5
    margin, best, k = max((alternate(f,directions[:,:4],origin+e) for e in origins),
                          key=lambda entry:entry[0])
    if margin <= 0:
        return dict(left=left,right=right,margin=margin)
    u,e,a,b,_,_ = model.refit(best[:4].real,left,right,scale)
    data = {**model.data,"mu":format(float(u),".13g"),"eta":format(float(e),".13g"),
            "kappaL":[format(float(a),".13g"),left],"kappaR":[format(float(b),".13g"),right]}
    ans = certify(data,96)
    return dict(data=data,margin=margin,count=ans["real_fermi_points"],
                distinct_unordered_pairs=(ans["unordered_pair_sums_including_doubles"]
                                          if ans["all_pair_sums_distinct"] else None),
                speed=ans["minimum_abs_cell_velocity_lower_bound"],
                chord=ans["minimum_pair_sum_chord_lower_bound"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair",action="append",nargs=2,metavar=("LEFT","RIGHT"))
    parser.add_argument("--shift",action="store_true")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    ctx.prec=384
    model=Symbol(center())
    f,d,scale=model.linearized()
    pairs = args.pair or [("0","6e-9"),("0","8e-9"),("0","1e-8"),
                          ("1e-8","-5e-8"),("1e-8","-5.5e-8"),("1e-8","-6e-8"),
                          ("1.2e-8","-6.5e-8"),("1.5e-8","-8e-8"),("1.5e-8","-8.5e-8")]
    checks=[]
    for left,right in pairs:
        row = fit_point(model,f,d,scale,left,right,args.shift)
        checks.append(row)
        print(left,right,row["margin"],row.get("count"),row.get("speed"),row.get("chord"))
    args.output.write_text(json.dumps(checks,indent=2)+"\n")


if __name__ == "__main__":
    main()
