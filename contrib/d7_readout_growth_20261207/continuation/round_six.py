"""Count reciprocal six-bit pairs after rounding or detuning the physical inputs.

The carrier comes from the exact rational path recurrence. The clock
probabilities come from P_7 in Q(sqrt(2)). Descartes' rule on Bernstein
intervals isolates all roots of the cosine polynomial on [-1,1].
"""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
import json
from math import comb
from pathlib import Path
import sys
from time import perf_counter

from flint import acb, acb_mat, arb as A, arb_mat as Mat, arb_poly, ctx, fmpq

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / 'd7_seven_bit_retuning_20261203'
sys.path.insert(0, str(HERE.parents[1]/'d7_all_n_20261129'))
sys.path.insert(0, str(PRIOR/'certificate'))
from path_transfer import hopping_matrix
from certify import bernstein_split, lower_decimal, sign

N=6


def rational(value):
    q=Fraction(value)
    return A(fmpq(q.numerator,q.denominator))


@lru_cache(None)
def transfer(mass):
    exact=hopping_matrix(N,Fraction(mass))
    return Mat([[rational(x) for x in row] for row in exact])


def weights():
    r=A(2).sqrt()
    return [(2-r)/16,A(1)/8,(2+r)/16,A(1)/4,(2+r)/16,A(1)/8,(2-r)/16]


def onsite(co):
    mu,eta,kl,kr,zeta=map(rational,co)
    w=weights()
    m=Mat(N,N)
    for i in range(N):
        m[i,i]=mu+eta*sum(w[i+1:])+zeta*w[i]
        if i+1<N:
            m[i,i+1]=m[i+1,i]=kl*sum(w[i+2:])+kr*sum(w[:i+1])
    return m


def bernstein(poly, degree):
    # x=2t-1. Convert t^j to B_{i,degree} with factor C(i,j)/C(degree,j).
    in_t=poly(arb_poly([-1,2]))
    return [sum(in_t[j]*comb(i,j)/comb(degree,j) for j in range(i+1))
            for i in range(degree+1)]


def isolate(poly, root_bits):
    queue=[(A(-1),A(1),bernstein(poly,N))]
    roots=[]
    excluded=0
    assert sign(poly(-1))*sign(poly(1)) != 0
    while queue:
        lo,hi,coeff=queue.pop()
        signs=[sign(a) for a in coeff]
        assert all(signs), 'Bernstein sign unresolved, increase precision or move cut'
        count=sum(a!=b for a,b in zip(signs,signs[1:]))
        if count==0:
            excluded+=1
        elif count==1:
            s0=sign(poly(lo))
            assert s0*sign(poly(hi))==-1
            while hi-lo>A((1,-root_bits)):
                mid=(lo+hi)/2
                s=sign(poly(mid))
                assert s, 'refinement midpoint ambiguous'
                if s==s0:
                    lo=mid
                else:
                    hi=mid
            roots.append(lo.union(hi))
        else:
            left,right=bernstein_split(coeff,A(1)/2)
            mid=(lo+hi)/2
            queue.extend(((lo,mid,left),(mid,hi,right)))
    return sorted(roots,key=lambda x:x.mid().fmpq()),excluded


def interpolants(t,m):
    verts=list(map(rational,('-4','-2','-1','1','3/2','2','4')))
    xs,dets,cof=[],[],[]
    for z in verts:
        x=(z+1/z)/2
        h=m+z*t+t.transpose()/z
        xs.append(x)
        dets.append(h.det())
        cof.append((-1)**(N-1)*h.charpoly()[1])
    # Transposing under z <-> 1/z makes the cofactors symmetric Laurent
    # polynomials. Their trace has degree at most five in cos(k).
    d=arb_poly.interpolate(xs,dets,algorithm='newton')
    c=arb_poly.interpolate(xs[:-1],cof[:-1],algorithm='newton')
    assert c(xs[-1]).overlaps(cof[-1])
    assert not d[N].contains(0) and d[N].overlaps(2**N*t.det())
    return d,c


def test(mass,co,root_bits=96):
    t=transfer(mass)
    m=onsite(co)
    det,cof=interpolants(t,m)
    dd=det.derivative()
    roots,empty=isolate(det,root_bits)
    slopes=[]
    for x in roots:
        assert not cof(x).contains(0)
        speed=((1-x*x).sqrt()*dd(x)/cof(x))
        assert sign(speed)
        slopes.append(abs(speed).lower())
    return dict(cosine_roots=len(roots),simple_fermi_points=2*len(roots),
                left_movers=len(roots),right_movers=len(roots),empty_Bernstein_cells=empty,
                minimum_abs_cell_slope_lower_bound=(lower_decimal(min(slopes)) if slopes else None))


def trace_window(mass,co):
    ti=transfer(mass).inv()
    m0=onsite([*co[:-1],'0'])
    wdiag=Mat(N,N)
    for i,v in enumerate(weights()[:N]):
        wdiag[i,i]=v
    wr_trace=(ti*wdiag).trace()
    old_trace=(ti*m0).trace()
    center=-old_trace/wr_trace
    halfwidth=12/abs(wr_trace)
    assert abs(old_trace)>12
    return dict(trace_WR1=wr_trace.str(22),trace_at_zero_WR1=old_trace.str(22),
                center=center.str(38),necessary_absolute_halfwidth=halfwidth.str(22),
                arbitrary_imaginary_swaps=True)


def continuous_guard(mass,co):
    # At real controls, k and -k have conjugate matrices. The same bounds
    # thus hold at all twelve extrema, even for a complex swap displacement.
    t=acb_mat(transfer(mass))
    m=acb_mat(onsite(co))
    w=weights()
    root_wr=acb_mat(N,N)
    for i,v in enumerate(w[:N]):
        root_wr[i,i]=v.sqrt()
    swaps=[sum(w[i+2:])+sum(w[:i+1]) for i in range(N-1)]
    all_norm=max((1+sum(w[i+1:])+w[i]+A(2).sqrt()*sum(swaps[j] for j in (i-1,i) if 0<=j<N-1)).upper()
                 for i in range(N))
    def infinity_norm(h):
        return max(sum(abs(h[i,j]) for j in range(N)).upper() for i in range(N))
    readout_widths=[]
    all_widths=[]
    extrema=[]
    for j in range(N+1):
        k=A.pi()*j/N
        z=acb(k.cos(),k.sin())
        h=m+z*t+z.conjugate()*t.transpose()
        d=h.det()
        assert d.imag.contains(0) and sign(d.real)
        extrema.append(sign(d.real))
        inv=h.inv()
        readout_widths.append((1/infinity_norm(root_wr*inv*root_wr)).lower())
        all_widths.append((1/(infinity_norm(inv)*all_norm)).lower())
    assert all(a==-b for a,b in zip(extrema,extrema[1:]))
    return dict(mass_fixed=mass,signs_at_0_through_pi=extrema,
                WR1_only_sufficient_absolute_halfwidth=lower_decimal(min(readout_widths)),
                seven_weak_real_coordinates_sufficient_common_absolute_halfwidth=lower_decimal(min(all_widths)),
                displacement_norm_per_unit_coordinate_sup=all_norm.str(18),
                covers_all_twelve_simple_unit_roots=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=HERE.parent/'points/reciprocal_first.json')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--bits',type=int,default=384)
    p.add_argument('--places',type=int,nargs='+',default=list(range(10,24)))
    args=p.parse_args()
    ctx.prec=args.bits
    d=json.loads(args.input.read_text())
    assert d['n']==6 and Decimal(d['kappaL'][1])==Decimal(d['kappaR'][1])==0
    co=[d['mu'],d['eta'],d['kappaL'][0],d['kappaR'][0],d['zeta']]
    mass=d['mass']
    start=perf_counter()
    out=dict(source=args.input.name,arb_bits=args.bits,cosine_root_bits=96,baseline=test(mass,co),
             readout_deletion=test(mass,[*co[:-1],'0']),readout_necessary=trace_window(mass,co),
             continuous_sufficient_guard=continuous_guard(mass,co),
             rounding_controls=['mass','mu','eta','Re(kappaL)','Re(kappaR)','zeta'],
             rounded=[],readout_only=[])
    with localcontext() as decimal_ctx:
        decimal_ctx.prec=100
        for places in args.places:
            unit=Decimal(1).scaleb(-places)
            m,*real=[str(Decimal(x).quantize(unit)) for x in [mass,*co]]
            out['rounded'].append(dict(places=places,source=[m,*real],**test(m,real)))
        for power in range(-22,-9):
            swing=Decimal(1).scaleb(power)
            for direction in (-1,1):
                z=Decimal(co[-1])+direction*swing
                out['readout_only'].append(dict(delta=str(direction*swing),**test(mass,[*co[:-1],str(z)])))
    out['elapsed_seconds']=round(perf_counter()-start,3)
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print('baseline',out['baseline'])
    print('rounding',[(r['places'],r['cosine_roots']) for r in out['rounded']])
    print('WR1',[(r['delta'],r['cosine_roots']) for r in out['readout_only']])


if __name__=='__main__':
    main()
