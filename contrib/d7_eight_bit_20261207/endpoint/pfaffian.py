"""Find real simultaneous Pfaffian zeros at k=±pi/2 of the n=8 skew family."""
import argparse
from collections import defaultdict
from decimal import Decimal as D, localcontext
from functools import lru_cache
import json
from pathlib import Path
import time

import numpy as np
from numpy.polynomial import polynomial as npp


def physical(mass):
    n, side = 8, 9
    dim = side*side
    lower = [[D(0)]*dim for _ in range(dim)]
    diag = []
    for i in range(dim):
        start = max(0,i-side)
        for j in range(start,i):
            hop = -int(i-j == side or (i-j == 1 and i//side == j//side))
            lower[i][j] = (hop-sum(lower[i][k]*diag[k]*lower[j][k] for k in range(start,j)))/diag[j]
        diag.append(2*mass-sum(lower[i][k]**2*diag[k] for k in range(start,i)))
        assert diag[-1] > 0

    def solve(rhs):
        sol = list(rhs)
        for i in range(dim):
            sol[i] -= sum(lower[i][j]*sol[j] for j in range(max(0,i-side),i))
        sol = [x/d for x,d in zip(sol,diag)]
        for i in reversed(range(dim)):
            sol[i] -= sum(lower[j][i]*sol[j] for j in range(i+1,min(dim,i+side+1)))
        return sol

    x = solve([D(i == n*side) for i in range(dim)])
    v = [solve([val if k%side == j else D(0) for k,val in enumerate(x)]) for j in range(n)]
    t = [[-2*sum(x[k]*sol[k] for k in range(i*side,(i+1)*side)) for sol in v] for i in range(n)]
    s=D(5).sqrt()
    w=[x/40 for x in (3-s,5-s,3+s,5+s,D(8),5+s,3+s,5-s,3-s)]
    return t,[sum(w[i+2:]) for i in range(n-1)],[sum(w[:i+1]) for i in range(n-1)]


def pfaffian_forms(t,l,r,scalar=D):
    """Return the homogeneous p_j of Pf(K+u L+v R) in the physical generators."""
    @lru_cache(None)
    def recur(indices):
        if not indices:
            return {(0,0):scalar(1)}
        i=indices[0]
        out=defaultdict(scalar)
        for pos,j in enumerate(indices[1:],start=1):
            sign=1 if pos%2 else -1
            terms=[(0,0,t[i][j]-t[j][i])]
            if j==i+1:
                terms += [(1,0,l[i]),(0,1,r[i])]
            for (a,b),c in recur(indices[1:pos]+indices[pos+1:]).items():
                for x,y,val in terms:
                    out[(a+x,b+y)]+=sign*val*c
        return out
    terms=recur(tuple(range(8)))
    return [[terms.get((d-j,j),scalar(0)) for j in range(d+1)] for d in range(5)]


def product(*polys):
    out=[D(1)]
    for p in polys:
        new=[D(0)]*(len(out)+len(p)-1)
        for i,a in enumerate(out):
            for j,b in enumerate(p):
                new[i+j]+=a*b
        out=new
    return out


def poly(p,x):
    val=D(0)
    for c in reversed(p):
        val=val*x+c
    return val


def directions(parts):
    sols=[]
    for chart in range(2):
        p0,p1,p2,p3,p4=[list(reversed(p)) if chart else list(p) for p in parts]
        combo=[a-b+c for a,b,c in zip(product(p0,p3,p3),product(p1,p2,p3),product(p1,p1,p4))]
        scale=max(map(abs,combo))
        for root in npp.polyroots([float(c/scale) for c in combo]):
            if abs(root.imag)>1e-7 or abs(root.real)>1.000001:
                continue
            y=D(str(root.real))
            derivative=[i*c for i,c in enumerate(combo) if i]
            for _ in range(8):
                slope=poly(derivative,y)
                if not slope:
                    break
                y -= poly(combo,y)/slope
            cubic=poly(p3,y)
            if not cubic:
                continue
            rad=-poly(p1,y)/cubic
            if rad<=0:
                continue
            x=rad.sqrt()
            u,v=(x*y,x) if chart else (x,x*y)
            if any(max(abs(u-sign*a),abs(v-sign*b))<D('1e-45')
                   for a,b in sols for sign in (-1,1)):
                continue
            sols.append((u,v))
    return sols


def det(a):
    a=[list(r) for r in a]
    out=D(1)
    for i in range(len(a)):
        j=max(range(i,len(a)),key=lambda j:abs(a[j][i]))
        if j!=i:
            a[j],a[i]=a[i],a[j]
            out=-out
        pivot=a[i][i]
        if not pivot:
            return D(0)
        out*=pivot
        for k in range(i+1,len(a)):
            factor=a[k][i]/pivot
            for h in range(i+1,len(a)):
                a[k][h]-=factor*a[i][h]
    return out


def interpolate(grid,values):
    """Newton divided differences to ascending power coefficients."""
    c=list(values)
    for k in range(1,len(c)):
        for j in range(len(c)-1,k-1,-1):
            c[j]=(c[j]-c[j-1])/(grid[j]-grid[j-k])
    p=[c[-1]]
    for j in range(len(c)-2,-1,-1):
        p=product(p,[-grid[j],D(1)])
        p[0]+=c[j]
    return p


def secular(t,l,r,u,v):
    beta=[u*x+v*y for x,y in zip(l,r)]
    def value(w):
        a=[[w*t[i][j]-t[j][i]/w for j in range(8)] for i in range(8)]
        for i,b in enumerate(beta):
            a[i][i+1]+=b
            a[i+1][i]-=b
        return det(a)
    ws=list(map(D,('-3','-2','-1.3','1.2','1.6','2','3')))
    ys=[(x+1/x)/2 for x in ws]
    vals=[value(w)/(y*y-1) for w,y in zip(ws,ys)]
    coeff=interpolate(ys,vals)
    norm=max(map(abs,coeff))
    # The roots here are nominative. The independent root verifier decides claims.
    roots=npp.polyroots([float(c/norm) for c in coeff])
    roots_in=sorted(z.real for z in roots if abs(z.imag)<1e-8 and abs(z.real)<1)
    return dict(u=str(u),v=str(v),inside_y=roots_in,
                endpoint_relative_det=[float(abs(value(D(j)))/norm) for j in [-1,1]],
                relative_extra_interpolation_error=float(abs(value(D('2.5'))-
                    (D('1.45')**2-1)*poly(coeff,D('1.45')))/norm),
                quotient_ascending=[str(z) for z in coeff])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--masses',nargs='+',required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    rows=[]
    start=time.monotonic()
    with localcontext() as ctx:
        ctx.prec=100
        for mass in args.masses:
            t,l,r=physical(D(mass))
            forms=pfaffian_forms(t,l,r)
            seeds=directions(forms)
            records=[secular(t,l,r,u,v) for u,v in seeds]
            rows.append(dict(mass=mass,solutions=records))
            print(mass,len(records),[len(a['inside_y']) for a in records],flush=True)
            args.output.write_text(json.dumps(dict(precision=100,elapsed=time.monotonic()-start,masses=rows),indent=2)+'\n')
if __name__=='__main__':
    main()
