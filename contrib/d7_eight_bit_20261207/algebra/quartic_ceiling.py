"""Necessary inequalities for >=12 unit roots of a self-inversive degree-16 band."""
import argparse
import json
from math import comb
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq

BASE=Path(__file__).resolve().parents[1]
PRIOR=BASE.parent/'d7_seven_bit_retuning_20261203'
sys.path.insert(0,str(PRIOR/'certificate'))
from certify import hopping, literal, lower_decimal, physical_matrices
from harmonic_test import laurent
from certify import chart, determinant_polynomial
sys.path.insert(0,str(PRIOR/'chiral'))
from check_exclusion import cuts, to_bernstein


def choose(j):
    return comb(12,j) if 0<=j<=12 else 0


def bound(j):
    """Coefficients multiplying |A0|, |A1|, |A2|, respectively."""
    a=choose(j-2)
    b=12*a-choose(j-1)+choose(j-3)
    c=choose(j)-12*choose(j-1)+78*a+12*choose(j-3)-choose(j-4)
    return c,b,a


def point(data):
    m,t=physical_matrices(data)
    _,_,parts,origin,infty=chart(m,t)
    poly=determinant_polynomial(parts,origin,infty)
    a=[abs(laurent(poly,j)) for j in range(9)]
    assert a[0].overlaps(abs(t.det())) and a[0]>0
    return {str(j):lower_decimal(a[j]/sum(x*y for x,y in zip(bound(j),a[:3]))) for j in range(3,9)}


def binomial_power(k):
    c=[fmpq(1)]
    for j in range(k):
        c=[(a-j*b)/(j+1) for a,b in zip([fmpq(0)]+c,c+[fmpq(0)])]
    return c


def sampled_coefficients(transfer,reference_det,radii):
    """Cauchy interpolation for a degree-sixteen determinant, with interval inputs."""
    assert not transfer.det().contains(0)
    size=2*transfer.nrows()+1
    roots=[acb(0,2*arb.pi()*i/size).exp() for i in range(size)]
    plans=[]
    for item in radii:
        radius=literal(item)
        nodes=[radius*w for w in roots]
        base=[transfer+s*s*transfer.transpose() for s in nodes]
        weights=[[roots[-(i*j)%size]/(size*radius**j*reference_det)
                  for i in range(size)] for j in range(9)]
        plans.append((nodes,base,weights))
    def observed(onsite):
        co=None
        for nodes,base,weights in plans:
            values=[(b+s*onsite).det() for s,b in zip(nodes,base)]
            sample=[sum(x*y for x,y in zip(row,values)) for row in weights]
            if co is None:
                co=sample
            else:
                co=[acb(x.real.intersection(y.real),x.imag.intersection(y.imag))
                    for x,y in zip(co,sample)]
        return co
    return observed


def phase_expansion(data,scale,mass_radius='0',control_radius='0',radii=()):
    """Recover top Laurent coefficients on the full physical two-phase plane."""
    n=data['n']
    assert n==8
    def onsite(l,r):
        return physical_matrices({**data,'kappaL':[data['kappaL'][0],l],
                                  'kappaR':[data['kappaR'][0],r]})
    m,t=onsite('0','0')
    reference_det=t.det()
    left=onsite(scale,'0')[0]-m
    right=onsite('0',scale)[0]-m
    if literal(mass_radius)>0:
        a,r=literal(data['mass']),literal(mass_radius)
        assert a-r>2*(arb.pi()/(n+2)).cos()
        # R(a)=(2aI-Adj)^(-1) is positive and R'=-2R² entrywise.
        # Thus -T_ij, a sum of products of three positive entries, is decreasing.
        tlo,thi=hopping(n,a-r),hopping(n,a+r)
        t=acb_mat(n,n,[x.union(y) for x,y in zip(tlo.entries(),thi.entries())])
    if literal(control_radius)>0:
        # The two physical fields are R1 and L1. The diagonal weights
        # 1-p_i,p_i sum to 1; the two positive swap weights sum to ≤1.
        error=arb(0,literal(control_radius))
        for i in range(n):
            m[i,i]+=error
            if i+1<n:
                m[i,i+1]+=error
                m[i+1,i]+=error
    if radii:
        base=m
        observed=sampled_coefficients(t,reference_det,radii)
    else:
        inverse=t.inv()
        base=inverse*m
        left=inverse*left
        right=inverse*right
        y=inverse*t.transpose()
        def observed(x):
            # Coefficients of det(I+s X+s² Y), using its companion linearization.
            c=acb_mat(2*n,2*n)
            for i in range(n):
                c[n+i,i]=1
                for j in range(n):
                    c[i,j],c[i,j+n]=-x[i,j],-y[i,j]
            ch=c.charpoly()
            return [ch[2*n-j] for j in range(n+1)]
    grid={(i,j):observed(base+i*left+j*right) for i in range(9) for j in range(9-i)}
    result=[]
    for degree in range(9):
        coeff={}
        for k in range(degree+1):
            for h in range(degree+1-k):
                diff=sum((-1)**(k-i+h-j)*comb(k,i)*comb(h,j)*grid[i,j][degree]
                         for i in range(k+1) for j in range(h+1))
                for i,a in enumerate(binomial_power(k)):
                    for j,b in enumerate(binomial_power(h)):
                        coeff[i,j]=coeff.get((i,j),acb(0))+diff*a*b
        for (i,j),value in coeff.items():
            # Simultaneous phase reversal conjugates the coefficient.
            if (i+j)%2:
                assert value.real.contains(0)
                coeff[i,j]=acb(0,value.imag)
            else:
                assert value.imag.contains(0)
                coeff[i,j]=acb(value.real,0)
        result.append(coeff)
    for u,v in ((-1,2),(3,-2)):
        ref=observed(base+u*left+v*right)
        for j,poly in enumerate(result):
            value=sum(co*u**a*v**b for (a,b),co in poly.items())
            assert value.overlaps(ref[j])
    return result


def chart_coefficients(polys,chart_name):
    result=[]
    for j,poly in enumerate(polys):
        q={}
        for (i,k),val in poly.items():
            # Homogenize in the reciprocal of the dominant scaled phase.
            idx=(i,k) if chart_name=='central' else (j-i-k,k if chart_name=='LL' else i)
            q[idx]=q.get(idx,acb(0))+val
        result.append(q)
    return result


def bernstein(polys,chart_name):
    polys=chart_coefficients(polys,chart_name)
    out=[]
    for j in range(3,9):
        degree=2*j
        powers=arb_mat(degree+1,degree+1)
        # With three nonnegative summands, (c0 a0 + c1 a1 + c2 a2)^2
        # <= 3 times the sum of squares. A positive result proves exclusion.
        for k,weight in [(j,1)]+[(k,-3*b*b) for k,b in enumerate(bound(j))]:
            shift=2*(j-k) if chart_name!='central' else 0
            items=list(polys[k].items())
            for pos,((a,b),z) in enumerate(items):
                for h in range(pos,len(items)):
                    (c,d),w=items[h]
                    xy=(a+c+shift,b+d)
                    powers[xy]+=weight*(1 if h==pos else 2)*(z.real*w.real+z.imag*w.imag)
        # Joint phase inversion conjugates q_j. Covers central x>=0.
        out.append(to_bernstein(degree,0)*powers*to_bernstein(degree,-1).transpose())
    return out


def cover(start,limit):
    stack=[(0,0,0,start)]
    counts={}
    area=0
    visited=0
    scale=128
    boxes=[]
    while stack and visited<limit:
        depth,ix,iy,vals=stack.pop()
        visited+=1
        for j,p in enumerate(vals,start=3):
            if all(v>0 for v in p):
                counts[j]=counts.get(j,0)+1
                area+=2**(scale-depth)
                break
        else:
            if depth>=96:
                boxes.append([depth,ix,iy])
                continue
            children=[[],[]]
            for p in vals:
                for group,trans in zip(children,cuts(p.nrows()-1)):
                    group.append(p*trans.transpose() if depth%2 else trans*p)
            for side,ps in enumerate(children):
                x,y=(ix,2*iy+side) if depth%2 else (2*ix+side,iy)
                stack.append((depth+1,x,y,ps))
    paths=boxes+[[d,x,y] for d,x,y,_ in stack]
    assert area+sum(2**(scale-d) for d,_,_ in paths)==2**scale
    return dict(complete=not paths,examined_boxes=visited,exclusions=counts,
                excluded_area=str(fmpq(area,2**scale)),unresolved_boxes=paths[:6],unresolved_count=len(paths))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--phase-scale',default='0.01')
    p.add_argument('--limit',type=int,default=2500)
    p.add_argument('--bits',type=int,default=1536)
    p.add_argument('--mass-radius',default='0')
    p.add_argument('--control-radius',default='0')
    p.add_argument('--direct-radii',nargs='+',default=[])
    p.add_argument('--point-only',action='store_true')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    ctx.prec=args.bits
    if any(not literal(x)>=0 for x in (args.mass_radius,args.control_radius)):
        p.error('mass and control radii must be nonnegative')
    if any(not literal(x)>0 for x in args.direct_radii):
        p.error('Cauchy radii must be positive')
    data=json.loads(args.input.read_text())
    j=dict(input=data,bits=args.bits,point_ratios_lower=point(data))
    if not args.point_only:
        polys=phase_expansion(data,args.phase_scale,args.mass_radius,args.control_radius,args.direct_radii)
        j['phase_unit']=args.phase_scale
        if args.mass_radius!='0' or args.control_radius!='0':
            j['mass_radius']=args.mass_radius
            j['independent_L1_R1_ReLL_ReRR_radii']=args.control_radius
        if args.direct_radii:
            j['cauchy_radii']=args.direct_radii
        j['charts']={s:cover(bernstein(polys,s),args.limit) for s in ('central','LL','RR')}
    args.output.write_text(json.dumps(j,indent=2)+'\n')
    print(j.get('charts',j['point_ratios_lower']))
