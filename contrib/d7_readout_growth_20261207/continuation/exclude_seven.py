"""Prove a seven-bit twelve-root exclusion over WR1 and both imaginary swaps.

Keep the literal mass, the two real fields, and the two real swaps fixed.
The input source is the original seven-bit five-pair witness. The angular
coefficient condition allows a free off-circle pair among fourteen roots.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys
from time import perf_counter

from flint import acb, acb_mat, arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / 'd7_seven_bit_retuning_20261203'
sys.path.insert(0, str(PRIOR/'certificate'))
sys.path.insert(0, str(PRIOR/'chiral'))
from certify import hopping, literal
from harmonic_test import bounds
from field_exclusion import (COEFFICIENT_BITS, integer_endpoints, interval_powers_numerator,
                             norm_squared, sqrt_upper)

N = 7
INDICES = ('WR1', 'imaginary_LL', 'imaginary_RR')


def matrices(data):
    mass = literal(data['mass'])
    angle = arb.pi()/9
    assert data['n'] == N and mass > 2*angle.cos()
    t = hopping(N, mass)
    weights = [2*((i+1)*angle).sin()**2/9 for i in range(8)]
    mu, eta, kl, kr = map(literal,[data['mu'],data['eta'],data['kappaL'][0],data['kappaR'][0]])
    matrices = [type(t)(N,N) for _ in range(4)]
    base,wr1,bl,br=matrices
    for i in range(N):
        base[i,i] = mu + eta*sum(weights[i+1:])
        wr1[i,i] = weights[i]
        if i+1 < N:
            l,r=sum(weights[i+2:]),sum(weights[:i+1])
            base[i+1,i]=base[i,i+1]=kl*l+kr*r
            bl[i,i+1],bl[i+1,i]=l,-l
            br[i,i+1],br[i+1,i]=r,-r
    return t,matrices


def coefficients(data):
    """Row-subset determinant, with the powers of i restored after expansion."""
    t, (base, wr1, left, right) = matrices(data)
    zero=(0,0,0,0)
    level={0:{zero:arb(1)}}
    for i in range(N):
        after={}
        for mask, terms in level.items():
            for j in range(N):
                if mask & 1 << j:
                    continue
                sign=(-1)**((mask>>(j+1)).bit_count())
                out=after.setdefault(mask|1<<j, {})
                entries=[(1,0,0,0,t[i,j]),(-1,0,0,0,t[j,i])]
                if i==j:
                    entries.extend([(0,0,0,0,base[i,j]),(0,1,0,0,wr1[i,j])])
                if abs(i-j)==1:
                    entries.extend([(0,0,0,0,base[i,j]), (0,0,1,0,left[i,j]), (0,0,0,1,right[i,j])])
                for q0,b0,l0,r0,v in entries:
                    scale=sign*v
                    for (q,b,l,r),c in terms.items():
                        key=q+q0,b+b0,l+l0,r+r0
                        out[key]=out.get(key,0)+scale*c
        level=after
    full=level[(1<<N)-1]
    lead=full[N,0,0,0]
    assert not lead.contains(0) and lead.overlaps(t.det())
    for (q,b,l,r),value in full.items():
        assert (value - (-1)**(l+r)*full.get((-q,b,l,r),0)).contains(0)
    ratios=[{} for _ in range(N+1)]
    for (q,b,l,r),v in full.items():
        if q<0:
            continue
        j=N-q
        assert b+l+r<=j
        # i^(l+r). The coefficient of each monomial is real or pure imaginary.
        ratios[j][b,l,r]=(-1)**((l+r)//2)*v/lead
    # Evaluate the expanded, normalized Laurent polynomial at unrelated
    # points of the physical symbol before any projective bounding.
    checks=0
    for vals in (('0','0','0'),('0.0031','0.007','-0.0017'),('-.5','1.25','-2')):
        b,l,r=map(literal,vals)
        m=acb_mat(base + b*wr1)+acb(0,1)*acb_mat(l*left+r*right)
        for z in (acb(2,1)/3,acb(-2),acb(1,4)/3):
            expanded=acb(0)
            for j,poly in enumerate(ratios):
                q=N-j
                f=sum(acb(0,1)**((c+d)%2)*v*b**a*l**c*r**d for (a,c,d),v in poly.items())
                expanded += f*z**q
                if q:
                    expanded += f.conjugate()/z**q
            assert (expanded-(m+z*acb_mat(t)+acb_mat(t.transpose())/z).det()/lead).contains(0)
            checks+=1
    return ratios,checks


def integers(ratios,chart,side):
    out={}
    for j,poly in enumerate(ratios):
        raw={}
        for orig,v in poly.items():
            powers=list(orig)
            parity=(orig[1]+orig[2])%2
            if chart>=0:
                v*=side**orig[chart]
                powers[chart]=j-sum(orig)
            key=tuple(powers),parity
            raw[key]=raw.get(key,0)+v
        out[j]=[(tuple((axis,k) for axis,k in enumerate(powers) if k),
                 j-sum(powers),parity,*integer_endpoints(value))
                for (powers,parity),value in raw.items()]
    return out


def cover(ratios,chart,side,cap):
    table=integers(ratios,chart,side)
    whole=Fraction(-1),Fraction(1)
    domain=[whole]*3
    if chart>=0:
        domain[chart]=Fraction(0),Fraction(1)
    # Each inequality depends only on magnitudes, so simultaneous conjugation
    # reverses the two imaginary coordinates. Exploit it also on the central
    # and WR1-dominant charts, independently of the sign of WR1.
    if chart in (-1,0):
        domain[1]=Fraction(0),Fraction(1)
    tested=0
    pending=[(domain,0)]
    leaves=Counter()
    depths=Counter()
    steps=list(bounds(N))
    worst=None
    while pending:
        box,depth=pending.pop()
        bits=max(max(a.denominator,b.denominator) for a,b in box).bit_length()-1
        ranges=[interval_powers_numerator(a,b,bits) for a,b in box]
        h=1<<bits if chart<0 else ranges[chart][1][1]
        one=1<<COEFFICIENT_BITS
        ceiling1=sqrt_upper(norm_squared(table[1],ranges,bits)[1])
        for j,a,b in steps:
            rhs=a*ceiling1*h**(j-1)+b*one*h**j
            lhs=norm_squared(table[j],ranges,bits)[0]
            if lhs>rhs**2:
                leaves[j]+=1
                depths[depth]+=1
                ratio=float(Fraction(lhs,rhs**2))**.5 if rhs else float('inf')
                if worst is None or ratio<worst[0]:
                    worst=(ratio,j,[[str(a),str(b)] for a,b in box])
                break
        else:
            if depth>=72 or tested>cap:
                raise ValueError(f'unresolved chart {chart} {side} depth {depth} boxes {tested}: {box}')
            axis=max(range(3), key=lambda i: box[i][1]-box[i][0])
            lo,hi=box[axis]
            mid=(lo+hi)/2
            for part in ((lo,mid),(mid,hi)):
                child=box.copy()
                child[axis]=part
                pending.append((child,depth+1))
        tested+=1
    volume=sum(Fraction(c,2**d) for d,c in depths.items())
    assert volume==1
    return dict(excluded_leaves=sum(depths.values()),max_depth=max(depths),
                covered_fraction=str(volume),leaves_by_harmonic={N-j:v for j,v in sorted(leaves.items())},
                smallest_leaf_ratio_display=worst[0],
                sample_hard_leaf=dict(harmonic=N-worst[1],bounds=worst[2]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=PRIOR/'witnesses/five_modes.json')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--bits',type=int,default=384)
    p.add_argument('--cap',type=int,default=200000)
    p.add_argument('--chart',choices=['all','central','positive_WR1','negative_WR1','imaginary_LL','imaginary_RR'],
                   default='all')
    args=p.parse_args()
    ctx.prec=args.bits
    start=perf_counter()
    data=json.loads(args.input.read_text())
    ratios,checks=coefficients(data)
    result=dict(fixed_real_controls=dict(n=N,mass=data['mass'],mu=data['mu'],eta=data['eta'],
                                         Re_kappaL=data['kappaL'][0],Re_kappaR=data['kappaR'][0]),
                unrestricted_real_controls=list(INDICES),arb_bits=args.bits,coefficient_dyadic_bits=COEFFICIENT_BITS,
                independent_direct_determinant_comparisons=checks,charts={})
    routes=[('central',-1,0),('positive_WR1',0,1),('negative_WR1',0,-1),
            ('imaginary_LL',1,1),('imaginary_RR',2,1)]
    for name,chart,side in routes:
        if args.chart not in ('all',name):
            continue
        result['charts'][name]=cover(ratios,chart,side,args.cap)
        print(name,result['charts'][name]['excluded_leaves'],flush=True)
    result['elapsed_seconds']=round(perf_counter()-start,3)
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
