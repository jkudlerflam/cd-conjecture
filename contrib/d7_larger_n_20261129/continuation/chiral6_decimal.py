"""Round a reciprocal n6 solution and split its ten Fermi points with one phase.

Reads/searches no microscopic entries outside the two fields and two swaps.
The determinant and its uniform-field derivative use independent direct
Hermitian elimination in the Cayley chart, with retained signed cofactors.
This Decimal file nominates physical tuples for an external exact audit.
"""
import argparse
from decimal import Decimal as D,localcontext
from itertools import combinations_with_replacement,combinations
import json
from math import atan
from pathlib import Path
import time

from refine6_decimal import carrier,generators,inverse_det,dot


def hermitian_det(matrix):
    a=[r.copy() for r in matrix]
    n=len(a)
    result=D(1)
    for i in range(n):
        p=max(range(i,n),key=lambda j:abs(a[j][j][0]))
        if i!=p:
            a[p],a[i]=a[i],a[p]
            for row in a:
                row[p],row[i]=row[i],row[p]
        d=a[i][i][0]
        assert d
        result*=d
        for j in range(i+1,n):
            bjr,bji=a[j][i][0]/d,a[j][i][1]/d
            for k in range(j,n):
                cr,ci=a[k][i]
                re=a[j][k][0]-bjr*cr-bji*ci
                im=D(0) if j==k else a[j][k][1]-bji*cr+bjr*ci
                a[j][k],a[k][j]=(re,im),(re,-im)
    return result


def poly_at(coeff,q):
    v=D(0)
    for c in reversed(coeff):
        v=v*q+c
    return v


def setup(coords):
    gen=generators()
    t,_=carrier(coords[0])
    base=[[sum(x*g[i][j] for x,g in zip(coords[1:],gen)) for j in range(6)] for i in range(6)]
    iq=[D(q) for q in range(-6,7)]
    vand=[[D(1)]+[q**k for k in range(1,13)] for q in iq]
    iv,_=inverse_det(vand)

    def polynomial(delta,left_phase,right_phase,need_velocity):
        determinants=[]
        derivatives=[]
        for q in iq:
            z=1+q*q
            matrix=[]
            for i in range(6):
                row=[]
                for j in range(6):
                    re=z*(base[i][j]+(delta if i==j else D(0)))+(1-q*q)*(t[i][j]+t[j][i])
                    im=2*q*(t[i][j]-t[j][i])
                    if abs(i-j)==1:
                        im+=(1 if j>i else -1)*z*(left_phase*gen[2][i][j]+right_phase*gen[3][i][j])
                    row.append((re,im))
                matrix.append(row)
            determinants.append(hermitian_det(matrix))
            if need_velocity:
                derivatives.append(z*sum(hermitian_det([r[:j]+r[j+1:] for i,r in enumerate(matrix) if i!=j]) for j in range(6)))
        coeff=[dot(row,determinants) for row in iv]
        deriv=[dot(row,derivatives) for row in iv] if need_velocity else None
        return coeff,deriv
    return polynomial


def inspect(polynomial,delta,left,right,velocities=False):
    coeff,cofactor=polynomial(delta,left,right,velocities)
    pos=list(map(D,('0','.32','.73','1.37','3.08','25')))
    markers=[-v for v in pos[:0:-1]]+pos
    roots=[]
    for a,b in zip(markers,markers[1:]):
        fa,fb=poly_at(coeff,a),poly_at(coeff,b)
        if fa*fb>=0:
            continue
        for _ in range(84):
            mid=(a+b)/2
            fm=poly_at(coeff,mid)
            if fm*fa<0:
                b,fb=mid,fm
            else:
                a,fa=mid,fm
        roots.append((a+b)/2)
    points=[((1-q*q)/(1+q*q),2*q/(1+q*q)) for q in roots]
    products=[(r*s-i*j,r*j+s*i) for (r,i),(s,j) in combinations_with_replacement(points,2)]
    chord=min((((r-s)**2+(i-j)**2).sqrt() for (r,i),(s,j) in combinations(products,2)),default=D(0))
    out=dict(delta=str(delta),left_phase=str(left),right_phase=str(right),
             roots_k=[2*atan(float(q)) for q in roots],pair_chord=str(chord))
    if velocities:
        dp=[i*c for i,c in enumerate(coeff) if i]
        v=[(1+q*q)*poly_at(dp,q)/2/poly_at(cofactor,q) for q in roots]
        out.update(slopes=[str(a) for a in v],min_abs_slope=str(min(map(abs,v))))
    return out


def run(args):
    before=time.monotonic()
    source=json.loads(args.base.read_text())
    with localcontext() as ctx:
        ctx.prec=args.digits
        coords=[D(v).quantize(D('1e-42')) for v in source['real_controls_and_mass']]
        polynomial=setup(coords)
        zero=D(0)
        real=inspect(polynomial,zero,zero,zero,True)
        assert len(real['roots_k'])==10
        scale=D(real['min_abs_slope'])
        best=None
        for delta_fraction in map(D,('.04','-.09','.15')):
            for fac in map(D,('.02','.2','2','20')):
                power=D(1).scaleb((fac*scale).adjusted())
                phase=(fac*scale).quantize(power/10)
                delta=(delta_fraction*scale).quantize(D(1).scaleb((delta_fraction*scale).adjusted()-1))
                trial=inspect(polynomial,delta,zero,phase)
                if len(trial['roots_k'])==10 and (best is None or D(trial['pair_chord'])>D(best['pair_chord'])):
                    best=trial
        assert best is not None
        best=inspect(polynomial,D(best['delta']),zero,D(best['right_phase']),True)
        mass,mu,eta,kl,kr=coords
        literal=dict(n=6,mass=str(mass),mu=str(mu+D(best['delta'])),eta=str(eta),
                     kappaL=[str(kl),'0'],kappaR=[str(kr),best['right_phase']])
        result=dict(decimal_digits=args.digits,real=real,chiral=best,literal=literal,
                    seconds=time.monotonic()-before)
        args.output.write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(dict(literal=literal,minimum_abs_slope=best['min_abs_slope'],pair_chord=best['pair_chord'])))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=Path(__file__).with_name('high_mass6.json'))
    p.add_argument('--digits',type=int,default=75)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args())
