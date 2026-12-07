"""Follow exact-mass, reciprocal four-root branches and bracket two fifth equations.

Each mass uses its own physical pair resolvent. The four equations prescribe
T4 zeros. One closing equation adds a zero at x=0; the other nulls F5, the
linear Chebyshev harmonic of the residual quartic. A sixth reciprocal pair
requires two residual roots. All floating hits are seeds for refine.py.
"""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy import optimize

from search import FourierTable, prior_seeds


def trace_rows():
    rows=np.eye(9)[:4].copy()
    rows[0,8]=-2
    for j in range(1,4):
        rows[j,8-j]=-1
    return rows


class Fixed:
    def __init__(self,table,mass):
        self.table=table
        self.mass=mass
        self.coeff,self.scale=table.table(mass)
        self.rows=trace_rows() @ self.coeff
        self.rows /= np.max(abs(self.rows),axis=1)[:,None]
        self.degree_amps=np.column_stack([np.sum(abs(self.rows[:,table.degrees==d]),axis=1)
                                          for d in range(9)])
        self.key=None

    def evaluate(self,x):
        if self.key is not None and np.array_equal(x,self.key):
            return self.val,self.jac
        self.key=x.copy()
        u=self.table.monomials(x)
        raw=self.rows @ u
        raw_jac=self.rows @ (self.table.powers.T*u[self.table.lower]).T
        # Balance simultaneously small but differently sized harmonics.
        # Differentiating the row scales keeps this an exact Newton Jacobian.
        radius=np.sqrt(x@x/4+1e-30)
        mon=radius**np.arange(9)
        weight=self.degree_amps @ mon
        dweight=(self.degree_amps @ (np.arange(9)*mon))[:,None]*x/(4*radius**2)
        self.val=raw/weight
        self.jac=(raw_jac-self.val[:,None]*dweight)/weight[:,None]
        return self.val,self.jac

    def solve(self,guess,steps=140):
        with np.errstate(all="ignore"):
            fit=optimize.root(lambda x:self.evaluate(x)[0], guess,
                              jac=lambda x:self.evaluate(x)[1],tol=2e-10,
                              options={"maxfev":steps, "factor":3})
            x=fit.x
            if not np.isfinite(x).all() or max(abs(x))>100:
                return None
            try:
                error=np.linalg.solve(self.evaluate(x)[1],self.evaluate(x)[0])
            except (ValueError, np.linalg.LinAlgError):
                return None
            if not np.isfinite(error).all() or max(abs(error))>5e-7*(1e-4+max(abs(x))):
                return None
        return x if x[np.argmax(abs(x))]>0 else -x

    def harmonics(self,x):
        f=self.coeff @ self.table.monomials(x)
        return f[4]-2*f[6]+2*f[8],f[5]


def aligned(x,ref):
    return x if x@ref>=0 else -x


def distinct(x,bank):
    return all(np.linalg.norm(aligned(x,p)-p)>1e-4*(1e-4+np.linalg.norm(x))
               for p in bank)


def bracket(table,first,second,goal):
    left,pl=first
    right,pr=second
    pr=aligned(pr,pl)
    fl=left.harmonics(pl)[goal]
    fr=right.harmonics(pr)[goal]
    if fl*fr>=0:
        return None
    for _ in range(18):
        m=(left.mass+right.mass)/2
        model=Fixed(table,m)
        guess=(pl+pr)/2
        actual=model.solve(guess)
        if actual is None:
            return None
        actual=aligned(actual,guess)
        if np.linalg.norm(actual-guess) > 1.5*np.linalg.norm(pl-pr)+1e-5:
            return None
        fc=model.harmonics(actual)[goal]
        if fc*fl<0:
            right,pr,fr=model,actual,fc
        else:
            left,pl,fl=model,actual,fc
        if abs(left.mass-right.mass)<1e-6:
            break
    model,x=(left,pl) if abs(fl)<abs(fr) else (right,pr)
    return {"target": ("t4-center","t4-f5")[goal], "mass":model.mass,
            "controls":(model.scale*x).tolist(),"bracket_width":abs(left.mass-right.mass)}


def scan(args):
    t0=time.monotonic()
    rng=np.random.default_rng(args.seed)
    table=FourierTable(8)
    initial=prior_seeds()
    report={"n":8,"seed":args.seed,"grid_gaps":[args.first,args.last],"steps":args.steps,
            "starts":args.starts,"restart_interval":args.restart_interval,
            "extra_starts":args.extra_starts,"method":"T4 four roots, center and F5 brackets",
            "calibration":{"relative_max_control_correction":5e-7},"levels":[],"seeds":[]}
    prior_model=None
    old=[]
    for idx,gap in enumerate(np.geomspace(args.first,args.last,args.steps)):
        model=Fixed(table,table.threshold+gap)
        current=[]
        transitions=[]
        if prior_model is not None:
            for x in old:
                phys=x*prior_model.scale/model.scale
                for guess in ((x+phys)/2,x,phys):
                    refit=model.solve(guess)
                    if refit is None:
                        continue
                    dx=np.linalg.norm(aligned(refit,guess)-guess)
                    if dx < .55*(1e-5+np.linalg.norm(guess)):
                        transitions.append((x,refit))
                        if distinct(refit,current):
                            current.append(refit)
                        break
        base_starts=args.starts+(args.extra_starts if idx%args.restart_interval==0 else 0)
        attempts=[*initial]
        for _ in range(base_starts):
            if rng.uniform()<.35:
                attempts.append(rng.normal(size=4)*10**rng.uniform(-3,.6,size=4))
            else:
                attempts.append(rng.normal(size=4)*10**rng.uniform(-3.4,.8))
        for guess in attempts:
            root=model.solve(guess)
            if root is not None and distinct(root,current):
                current.append(root)
        signs=[0,0]
        if prior_model is not None:
            for x,refit in transitions:
                oldvals=prior_model.harmonics(x)
                newvals=model.harmonics(aligned(refit,x))
                for goal in (0,1):
                    if oldvals[goal]*newvals[goal]>=0:
                        continue
                    signs[goal]+=1
                    candidate=bracket(table,(prior_model,x),(model,refit),goal)
                    if candidate and all(c["target"]!=candidate["target"]
                                         or abs(c["mass"]-candidate["mass"])>8e-6
                                         or max(abs(np.array(c["controls"])
                                                    -candidate["controls"]))>1e-6
                                         for c in report["seeds"]):
                        report["seeds"].append(candidate)
        report["levels"].append({"gap":float(gap),"mass":model.mass,"random":base_starts,
                                 "branches":len(current),"continued":len(transitions),
                                 "candidate_sign_changes":signs})
        report["elapsed_seconds"]=time.monotonic()-t0
        args.output.write_text(json.dumps(report,indent=2)+"\n")
        print(idx,round(model.mass,7),len(current),signs,len(report["seeds"]),
              round(report["elapsed_seconds"],2),flush=True)
        old,prior_model=current,model


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--first",type=float,default=.7)
    p.add_argument("--last",type=float,default=.004)
    p.add_argument("--steps",type=int,default=42)
    p.add_argument("--starts",type=int,default=15)
    p.add_argument("--extra-starts",type=int,default=110)
    p.add_argument("--restart-interval",type=int,default=6)
    p.add_argument("--seed",type=int,default=812072)
    p.add_argument("--output",type=Path,required=True)
    scan(p.parse_args())
