"""Bounded n=6 search on the literal controls, seeking five Fermi pairs.

F4=F6, F3=F2=F1=0 uses exactly the n5 projective cubic/quartic/quintic
machinery shifted by one harmonic. D=F0+2(F5+2 F6 x) T5(x), x=cos k.
Check F0 compared with 2(|F5|-2|F6|) and bracket its changes of sign
along a continuous, positively gapped carrier branch.
"""
import argparse
import copy
import json
from pathlib import Path
import time

import numpy as np
from scipy import linalg, optimize

from inverse import Inverse, calibration, literal_diagnostics, onsite
from partial import candidates, direct_fit


def shifted(full):
    view = copy.copy(full)
    view.tab, view.scales, view.dtab = full.tab[1:], full.scales[1:], full.dtab[1:]
    return view


def diagnostics(full, x):
    f = full.tab @ full.monomials(x)
    physical = f[5]
    error = max(abs(f[[1, 2, 3, 4]] - np.array([0., 0., 0., f[6]])))
    # The alternating determinant has to beat both det(T) and the residual
    # in all four defining harmonic equalities.
    tolerance = 2 * (abs(f[5]) - 2*abs(f[6])) - 8*error
    return dict(f0=float(f[0]), f5=float(physical), f6=float(f[6]),
                f0_over_abs_f5=float(f[0]/abs(physical)) if physical else None,
                residual_over_abs_f5=float(error/abs(physical)) if physical else None,
                normalized_tolerance=float(tolerance),
                predicted_sign_test=bool(abs(f[0])<tolerance))


def test_physical(full, x, diagnostics):
    if not diagnostics["predicted_sign_test"]:
        return None
    m = onsite(full.basis, x*full.scale)
    extrema = np.pi*np.arange(6)/5
    signs, gap_ratios = [], []
    for k in extrema:
        z = np.exp(1j*k)
        h = m + z*full.t + z.conjugate()*full.t.T
        vals = linalg.eigvalsh(h)
        signs.append(int(np.prod(np.sign(vals))))
        gap_ratios.append(float(min(abs(vals))/max(abs(vals))))
    if any(a*b!=-1 for a,b in zip(signs,signs[1:])) or min(gap_ratios)<3e-13:
        return dict(status="endpoint_check_failed_or_unresolved", signs=signs,
                    minimum_extremal_gap_ratio=min(gap_ratios))
    obs = literal_diagnostics(full.t, m, samples=2048)
    obs2 = literal_diagnostics(full.t, m, samples=4096)
    if obs["count"] != 10 or obs2["count"] != 10:
        return dict(status="direct_count_unresolved", extrema_signs=signs,
                    direct_counts=[obs["count"], obs2["count"]])
    return dict(status="floating_physical_pass", extrema_signs=signs,
                minimum_extremal_gap_ratio=min(gap_ratios),
                two_grid_max_angle_error=float(max(abs(np.array(obs["roots"])-obs2["roots"]))),
                real=obs, chiral=full.chiral_candidates(x,True))


def refine(left,right):
    ml, xl, fl = left
    mr, xr, fr = right
    # F0 is even in all four real controls at n6. Align the two projective
    # directions before interpolating so a global sign choice cannot mimic
    # a branch jump.
    if xl @ xr < 0:
        xr = -xr
    best = None
    for _ in range(70):
        mass = (ml + mr)/2
        if mass in (ml, mr):
            break
        full = Inverse(6,mass)
        guess = (xl+xr)/2
        x, e = direct_fit(shifted(full), guess)
        if e>1e-9 or linalg.norm(x-guess)>.2*(1+linalg.norm(guess)):
            return dict(status="branch_validation_failed", mass=mass, scaled_fit_error=e)
        diag = diagnostics(full,x)
        r = abs(diag["f0_over_abs_f5"]) if diag["f0_over_abs_f5"] is not None else float("inf")
        if best is None or r < best[0]:
            best = (r,mass,x,diag,full)
        if r < .02:
            break
        if diag["f0"]*fl>0:
            ml,xl,fl=mass,x,diag["f0"]
        else:
            mr,xr,fr=mass,x,diag["f0"]
    if best is None:
        return dict(status="indistinguishable_mass_endpoints")
    _,mass,x,diag,full=best
    return dict(status="refined",mass=mass,real_controls=(x*full.scale).tolist(),
                harmonics=diag,physical=test_physical(full,x,diag))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--masses",type=float,nargs="+",required=True)
    p.add_argument("--seed",type=int,default=3581)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if len(args.masses)>30:
        raise ValueError("bounded probe accepts at most thirty masses")
    start=time.monotonic()
    out=dict(n=6,calibration=calibration(),masses=[],brackets=[])
    previous=[]
    for mass in sorted(set(args.masses)):
        full=Inverse(6,mass)
        xs,summary=candidates(shifted(full),args.seed)
        records=[]
        for x in xs:
            diag=diagnostics(full,x)
            records.append(dict(x=x.tolist(),real_controls=(x*full.scale).tolist(),
                                harmonics=diag,physical=test_physical(full,x,diag)))
        if previous and records:
            a=np.array([d["x"] for d in previous])
            b=np.array(xs)
            overlap=(a/linalg.norm(a,axis=1)[:,None])@(b/linalg.norm(b,axis=1)[:,None]).T
            old,new=optimize.linear_sum_assignment(1-abs(overlap))
            for i,j in zip(old,new):
                fv=previous[i]["harmonics"]["f0"]
                fw=records[j]["harmonics"]["f0"]
                if abs(overlap[i,j])>.96 and fv*fw<0:
                    ans=refine((last_mass,a[i],fv),(mass,b[j],fw))
                    out["brackets"].append(dict(left=[last_mass,int(i)],right=[mass,int(j)],
                                                direction_overlap=float(overlap[i,j]),result=ans))
        out["masses"].append(dict(mass=mass,hopping_norm=full.scale,projective=summary,
                                  branches=records))
        previous,last_mass=records,mass
        out["elapsed_seconds"]=time.monotonic()-start
        args.output.write_text(json.dumps(out,indent=2)+"\n")
        print(json.dumps(dict(mass=mass,branches=len(records),brackets=len(out["brackets"]),
                              elapsed=out["elapsed_seconds"])),flush=True)


if __name__=="__main__":
    main()
