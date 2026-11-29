"""Bounded high-precision imaginary-swap direction search on one real n6 tuple.

Normalize two nonzero generators by their smaller absolute coefficient.
Solve a two-dimensional linear minimax on actual physical angular
responses, and check the complete perturbed Cayley determinant for each
sample. Only the final certificates use exact real-algebraic arithmetic.
"""
import argparse
from decimal import Decimal as D, getcontext
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import time

import numpy as np

from refine6 import hopping, symbol_det, weights


def polynomial_value(p,x):
    out=D(0)
    for v in reversed(p):
        out=out*x+v
    return out


def derivative(p):
    return [D(j)*p[j] for j in range(1,len(p))]


def interpolation(nodes):
    basis=[]
    for j,x in enumerate(nodes):
        p=[D(1)]
        for i,z in enumerate(nodes):
            if i==j:
                continue
            p=[a/(x-z) for a in [b-z*c for b,c in zip([D(0)]+p,p+[D(0)])]]
        basis.append(p)
    return basis


def cayley(q):
    return (1-q*q)/(1+q*q),2*q/(1+q*q)


def locate(p):
    size=max(map(abs,p))
    roots=np.roots(np.array([float(z/size) for z in p[::-1]]))
    guesses=sorted(r.real for r in roots if abs(r.imag)<1e-7*(1+abs(r.real)))
    q=[]
    dp=derivative(p)
    for g in guesses:
        x=D(str(g))
        eps=D("1e-7")*(1+abs(x))
        if polynomial_value(p,x-eps)*polynomial_value(p,x+eps)>=0:
            continue
        for _ in range(3):
            x-=polynomial_value(p,x)/polynomial_value(dp,x)
        q.append(x)
    return q


def chord(xs):
    return min(((a-c)**2+(b-d)**2).sqrt() for (a,b),(c,d) in combinations(xs,2))


class Physical:
    def __init__(self,inp):
        self.y=[D(inp["mu"]),D(inp["eta"]),D(inp["kappaL"][0]),D(inp["kappaR"][0])]
        self.mass=D(inp["mass"])
        self.t=hopping(self.mass)
        self.w=weights()
        self.step=D("1e-30")
        self.nodes=[D(j)/2 for j in range(-6,7)]
        self.interp=interpolation(self.nodes)

    def polynomial(self,a,b,mu=D(0)):
        vals=[(1+q*q)**6*symbol_det(self.t,self.w,self.y,*cayley(q),a,b,mu)
              for q in self.nodes]
        return [sum(f*w for f,w in zip(vals,c)) for c in zip(*self.interp)]

    def differential(self,a,b,which):
        z=self.step
        if which=="mu":
            pp,pm=self.polynomial(a,b,z),self.polynomial(a,b,-z)
        else:
            l,r=(z,D(0)) if which=="L" else (D(0),z)
            pp,pm=self.polynomial(a+l,b+r),self.polynomial(a-l,b-r)
        return [(x-y)/(2*z) for x,y in zip(pp,pm)]

    def response(self):
        p=self.polynomial(D(0),D(0))
        q=locate(p)
        assert len(q)==10
        dp=derivative(p)
        derivs=[self.differential(D(0),D(0),w) for w in ("L","R")]
        a=[[-2*polynomial_value(v,x)/((1+x*x)*polynomial_value(dp,x))
            for v in derivs] for x in q]
        c36=(1+D(5).sqrt())/4
        c72=(D(5).sqrt()-1)/4
        ext=[((1-c)/(1+c)).sqrt() for c in (c36,c72,-c72,-c36)]
        b=[[polynomial_value(v,x)/polynomial_value(p,x) for v in derivs] for x in ext]
        return a,b

    def observe(self,a,b,with_slopes=False):
        p=self.polynomial(a,b)
        q=locate(p)
        out=dict(count=len(q))
        if len(q)!=10:
            return out
        units=[cayley(v) for v in q]
        pairs=[(x*z-y*w,x*w+y*z) for (x,y),(z,w) in combinations_with_replacement(units,2)]
        out.update(root_chord=float(chord(units)),pair_chord=float(chord(pairs)))
        if with_slopes:
            dp=derivative(p)
            dm=self.differential(a,b,"mu")
            v=[(1+x*x)*polynomial_value(dp,x)/(2*polynomial_value(dm,x)) for x in q]
            out.update(slopes=[float(y) for y in v],min_slope=float(min(map(abs,v))))
        return out


def max_response(rows,u):
    return max(abs(a*u[0]+b*u[1]) for a,b in rows)


def minimax(rows):
    """On each face, maximum of signed affine lines attains its minimum
    at the boundary or at a crossing. Global sign is immaterial.
    """
    best=None
    for fixed in (0,1):
        for sg in (1,-1):
            lines=[(s*r[fixed],s*sg*r[1-fixed]) for r in rows for s in (1,-1)]
            trials={D(1)}
            for (a,b),(c,d) in combinations(lines,2):
                if b!=d:
                    ratio=(c-a)/(b-d)
                    if ratio>=1:
                        trials.add(ratio)
            for r in trials:
                u=(D(1),sg*r) if fixed==0 else (sg*r,D(1))
                val=max_response(rows,u)
                if best is None or val<best[0]:
                    best=val,u
    return best


def directions(a,b,pilot):
    aims=[minimax(a),minimax(b)]
    table={(D(1),D(0)),(D(0),D(1))}
    for _,u in aims:
        table.add(u)
        if pilot:
            continue
        larger=int(abs(u[1])>abs(u[0]))
        for f in ("0.6","0.8","0.9","0.95","0.98","0.995","1.005",
                  "1.02","1.05","1.1","1.2","1.5"):
            z=list(u)
            z[larger]*=D(f)
            lo=min(map(abs,z))
            table.add((z[0]/lo,z[1]/lo))
    return sorted(table),aims


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--pilot",action="store_true")
    args=p.parse_args()
    getcontext().prec=83
    inp=json.loads(args.input.read_text())
    model=Physical(inp)
    a,b=model.response()
    directions_,aims=directions(a,b,args.pilot)
    scanned={}
    reference=max(map(abs,[model.y[0],model.y[0]+model.y[1],*model.y[2:]]))
    start=time.monotonic()

    def sample(l,r):
        # Literal three-significant-figure imaginary amplitudes.
        la,ra=D(format(l,".3g")),D(format(r,".3g"))
        if (la,ra) in scanned:
            return
        obs=model.observe(la,ra)
        lo=min(abs(x) for x in (la,ra) if x)
        scanned[la,ra]=dict(kLim=str(la),kRim=str(ra),spread=float(reference/lo),**obs)

    sample(D(0),D("1e-14"))
    for u in directions_:
        # Both angular root shifts and endpoint determinant margins define
        # physical scales. Nonlinear persistence is checked independently.
        sc=min(D("0.55")/max_response(a,u),1/max_response(b,u))
        factors=("0.3","0.9") if args.pilot else (
            "0.05","0.12","0.25","0.4","0.55","0.7","0.85","1",
            "1.15","1.35","1.7","2.3","3.5","5","8")
        for f in factors:
            sample(sc*D(f)*u[0],sc*D(f)*u[1])
    items=list(scanned.values())
    retained=[v for v in items if v["count"]==10 and v["pair_chord"]>1e-7]
    guard=[v for v in retained if v["pair_chord"]>1e-3 and v["root_chord"]>.15]
    def describe(v):
        l,r=D(v["kLim"]),D(v["kRim"])
        d=dict(inp)
        d["kappaL"]=[inp["kappaL"][0],str(l)]
        d["kappaR"]=[inp["kappaR"][0],str(r)]
        return dict(input=d,spread=v["spread"],**model.observe(l,r,True))
    result=dict(input=str(args.input),precision=getcontext().prec,directions=len(directions_),
                samples=len(items),count_histogram={k:sum(v["count"]==k for v in items)
                           for k in sorted({v["count"] for v in items})},
                response_angular=[[str(z) for z in r] for r in a],
                response_endpoint=[[str(z) for z in r] for r in b],
                minimax=[dict(value=str(v),direction=[str(z) for z in u]) for v,u in aims],
                single_rr_baseline=describe(scanned[D(0),D("1e-14")]),
                smallest_spread=describe(min(retained,key=lambda x:x["spread"])),
                smallest_spread_guarded=describe(min(guard,key=lambda x:x["spread"])) if guard else None,
                largest_chord=describe(max(retained,key=lambda x:x["pair_chord"])),
                elapsed_seconds=time.monotonic()-start,observations=items)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    for name in ["single_rr_baseline","smallest_spread","smallest_spread_guarded"]:
        print(name,result[name],flush=True)


if __name__=="__main__":
    main()
