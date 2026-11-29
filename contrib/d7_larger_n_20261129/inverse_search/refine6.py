"""High-precision physical refinement of a single n6 IAS bracket.

Only Python's Decimal is needed. Solve for five prescribed positive
Chebyshev momenta with four literal real coefficients and the carrier
mass. Use the exact sqrt(2) clock, probe one imaginary swap, and check
physical slopes by det'(k) / partial_mu det at the actual crossing.
These rounded Decimal evaluations are independent numerical diagnostics.
"""
import argparse
from decimal import Decimal as D, getcontext
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import time


def inverse(a):
    rows = len(a)
    b = [row[:] + [D(i==j) for j in range(rows)] for i,row in enumerate(a)]
    for i in range(rows):
        p = max(range(i,rows),key=lambda j:abs(b[j][i]))
        b[i], b[p] = b[p], b[i]
        v=b[i][i]
        b[i] = [x/v for x in b[i]]
        for j in range(rows):
            if i!=j and b[j][i]:
                w=b[j][i]
                b[j] = [a-w*z for a,z in zip(b[j],b[i])]
    return [r[rows:] for r in b]


def hopping(m):
    b=7
    a = [[D(2)*m if i==j else -D(abs(i//b-j//b)+abs(i%b-j%b)==1)
          for j in range(b*b)] for i in range(b*b)]
    r=inverse(a)
    x=[row[6*b] for row in r]
    return [[-2*sum(x[a]*r[a][b0]*x[b0] for a in range(i*b,(i+1)*b)
                    for b0 in range(j,b*b,b)) for j in range(6)] for i in range(6)]


def weights():
    h=D(1)/D(2).sqrt()
    w=[v/8 for v in [1-h,D(1),1+h,D(2),1+h,D(1),1-h]]
    return ([sum(w[i+1:]) for i in range(6)], [sum(w[i+2:]) for i in range(5)],
            [sum(w[:i+1]) for i in range(5)])


def cheb_roots():
    a,b = [((5+s*D(5).sqrt())/8).sqrt() for s in (1,-1)]
    return [-a,-b,D(0),b,a]


def hermitian_det(re,im):
    """Pivoted complex Hermitian elimination, keeping a real determinant."""
    n=len(re)
    prod=D(1)
    for i in range(n):
        p=max(range(i,n),key=lambda j:abs(re[j][j]))
        if p!=i:
            for mat in (re,im):
                mat[i],mat[p]=mat[p],mat[i]
                for row in mat:
                    row[i],row[p]=row[p],row[i]
        v=re[i][i]
        if not v:
            raise ArithmeticError("zero diagonal pivot")
        prod*=v
        for j in range(i+1,n):
            u,w=re[j][i]/v,im[j][i]/v
            for k in range(i+1,j+1):
                a,b=re[k][i],im[k][i]
                re[j][k]-=u*a+w*b
                im[j][k]-=w*a-u*b
                re[k][j],im[k][j]=re[j][k],-im[j][k]
    return prod


def symbol_det(t,w,y,c,s,il=D(0),ir=D(0),shift=D(0)):
    mu,eta,kl,kr=y
    p,l,r=w
    re=[[(t[i][j]+t[j][i])*c for j in range(6)] for i in range(6)]
    im=[[(t[i][j]-t[j][i])*s for j in range(6)] for i in range(6)]
    for i in range(6):
        re[i][i]+=mu+eta*p[i]+shift
        if i<5:
            re[i][i+1]+=kl*l[i]+kr*r[i]
            re[i+1][i]=re[i][i+1]
            im[i][i+1]+=il*l[i]+ir*r[i]
            im[i+1][i]=-im[i][i+1]
    return hermitian_det(re,im)


def solve(y, digits):
    step=D(10)**(-digits//3)
    w=weights()
    cs=[(c,(1-c*c).sqrt()) for c in cheb_roots()]
    residuals=[]
    for _ in range(9):
        t=hopping(y[-1])
        def value(t,y):
            return [symbol_det(t,w,y[:4],c,s) for c,s in cs]
        f=value(t,y)
        residuals.append(str(max(map(abs,f))))
        if max(map(abs,f))<D(10)**(-digits+20):
            break
        columns=[]
        for j in range(5):
            yp,ym=y[:],y[:]
            yp[j]+=step
            ym[j]-=step
            tp,tm=(hopping(yp[-1]),hopping(ym[-1])) if j==4 else (t,t)
            columns.append([(a-b)/(2*step) for a,b in zip(value(tp,yp),value(tm,ym))])
        ji=inverse([list(r) for r in zip(*columns)])
        y=[v-sum(a*b for a,b in zip(row,f)) for row,v in zip(ji,y)]
    return y,residuals


def chiral_check(t,w,y,il,ir,iterations):
    ca=cheb_roots()
    recip=sorted(sign*((1-c)/(1+c)).sqrt() for c in ca for sign in (1,-1))
    limits=[D(-40)]+[(a+b)/2 for a,b in zip(recip,recip[1:])]+[D(40)]
    def coords(q):
        return (1-q*q)/(1+q*q),2*q/(1+q*q)
    def secular(q,shift=D(0)):
        return symbol_det(t,w,y,*coords(q),il,ir,shift)
    vals=[secular(q) for q in limits]
    if any(a*b>=0 for a,b in zip(vals,vals[1:])):
        return None
    roots=[]
    for a,b,fa in zip(limits,limits[1:],vals):
        for _ in range(iterations):
            q=(a+b)/2
            f=secular(q)
            if fa*f>0:
                a=q
            else:
                b=q
        roots.append((a+b)/2)
    units=[coords(q) for q in roots]
    pairs=[(a*c-b*d,a*d+b*c) for (a,b),(c,d) in combinations_with_replacement(units,2)]
    def chord(xs):
        return min(((a-c)**2+(b-d)**2).sqrt() for (a,b),(c,d) in combinations(xs,2))
    velocities=[]
    delta=D("1e-32")
    for q in roots:
        dk=(secular(q+delta)-secular(q-delta))*(1+q*q)/(4*delta)
        dl=(secular(q,delta)-secular(q,-delta))/(2*delta)
        velocities.append(dk/dl)
    return dict(tan_half_roots=[str(v) for v in roots],root_chord=str(chord(units)),
                pair_chord=str(chord(pairs)),slopes=[str(v) for v in velocities],
                minimum_absolute_slope=str(min(map(abs,velocities))))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("ias",type=Path)
    p.add_argument("--bracket",type=int,default=0)
    p.add_argument("--dps",type=int,default=105)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    getcontext().prec=args.dps
    start=time.monotonic()
    inp=json.loads(args.ias.read_text(),parse_float=D)
    record=inp["brackets"][args.bracket]["result"]
    y,err=solve(record["real_controls"]+[record["mass"]],args.dps)
    # Fit with full precision, then choose a literal 66-significant-digit tuple.
    strings=[format(z,".66g") for z in y]
    y=[D(z) for z in strings]
    t,w=hopping(y[4]),weights()
    best=None
    for phase in (D("1e-19"),D("3e-19"),D("1e-18"),D("3e-18"),
                  D("1e-17"),D("3e-17"),D("1e-16"),D("3e-16"),
                  D("1e-15"),D("3e-15"),D("1e-14")):
        for a,b in ((phase,D(0)),(D(0),phase)):
            obs=chiral_check(t,w,y[:4],a,b,48)
            if obs and (best is None or D(obs["pair_chord"])>best[0]):
                best=D(obs["pair_chord"]),a,b
    if best is None:
        raise ArithmeticError("no ten-root chiral lift retained")
    _,a,b=best
    obs=chiral_check(t,w,y[:4],a,b,110)
    inputs=dict(n=6,mass=str(y[-1]),mu=str(y[0]),eta=str(y[1]),
                kappaL=[str(y[2]),str(a)],kappaR=[str(y[3]),str(b)])
    out=dict(decimal_precision=args.dps,real_newton_absolute_det_residuals=err,
             input=inputs,diagnostics=obs,elapsed_seconds=time.monotonic()-start)
    args.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(dict(input=inputs,pair_chord=obs["pair_chord"],
                          min_slope=obs["minimum_absolute_slope"],elapsed=out["elapsed_seconds"])))


if __name__=="__main__":
    main()
