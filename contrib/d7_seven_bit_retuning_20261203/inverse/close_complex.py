"""Use mass as a seventh control to close one additional complex harmonic.

The two imaginary swaps are parameterized as (s, su) or (su, s), with
v=s^2. The imaginary Fourier equations are divided by s on the physical
v>0 chart. All Newton derivatives include the derivative of this division.
"""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys
from collections import Counter
from math import comb

from flint import acb, acb_mat as C, arb as A, arb_mat as M
from size_continuation import carrier, clock, column, ctx, length, mass_threshold, numeral

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'certificate'))
from certify import certify
from harmonic_test import harmonic_test


@lru_cache(None)
def transform():
    zs=[A(x) for x in ('-4','-2','-1.3','1.3','2','4','-1','1')]
    re=M([[1,*[z**j+1/z**j for j in range(1,8)]] for z in zs]).inv().mid()
    im=M([[z**j-1/z**j for j in range(1,7)] for z in zs[:6]]).inv().mid()
    gs=[C(h) for h in clock(7)]
    skew=[C(7,7,[g[i,j]*acb(0,1 if j>i else -1) for i in range(7)
                 for j in range(7)]) for g in gs[2:]]
    return zs,re,im,gs,skew


@lru_cache(128)
def transport(mass_key):
    m=A(mass_key)
    if not m>mass_threshold(7):
        raise ValueError('carrier threshold')
    t,dt,scale=carrier(7,m)
    return C(t),C(dt),scale


def rows(scheme,extra):
    if scheme=='low':
        out=[(0,0),(1,0),(1,1),(2,0),(2,1),(3,0)]
        return out+[(3,1)] if extra else out
    out=[(5,0),(5,1),(4,0),(4,1),(3,0),(3,1)]
    return out+[(2,int(extra=='imag'))] if extra else out


def sample(y,chart,scheme,extra,free):
    m,mu,eta,l,r,v,u=y.entries()
    if not A('1e-35')<v or not v<A('1e5') or not abs(u)<500 or not m<12:
        raise ValueError('physical phase chart')
    s=v.sqrt().mid()
    t,dt,scale=transport(m.mid().str(72,radius=False))
    zs,re,im,gs,skew=transform()
    first,second=skew if chart=='L' else list(reversed(skew))
    direction=first+u*second
    onsite=s*direction
    for c,g in zip((mu,eta,l,r),gs):
        onsite+=c*g
    fixed=gs+[direction/(2*s),s*second]
    values=[]
    for z in zs:
        h=onsite+z*t+t.transpose()/z
        det=h.det()
        inv=h.inv()
        dg=([z*dt+dt.transpose()/z] if free else [])+fixed
        values.append([det,*[det*(inv*g).trace() for g in dg]])
    real=(re*C(values).real).mid()
    imag=(im*C(values[:6]).imag).mid()
    equations=[]
    for q,parity in rows(scheme,extra):
        if parity:
            row=[imag[q-1,j]/s for j in range(imag.ncols())]
            # Column zero holds the value. v follows the four real controls.
            row[6 if free else 5]-=row[0]/(2*v)
        else:
            row=[real[q,j] for j in range(real.ncols())]
        equations.append(row)
    return (column([r[0] for r in equations]).mid(),M([r[1:] for r in equations]).mid(),
            [acb(real[q,0],imag[q-1,0] if 1<=q<=6 else 0) for q in range(8)],scale)


def initial(row):
    mass=A(str(row['mass']))
    scale=transport(mass.mid().str(72,radius=False))[2]
    mu,eta,l,r,a,b=[A(str(i))/scale for i in row['controls_mu_eta_reL_reR_imL_imR']]
    if row['chart']=='R':
        a,b=b,a
    return column([mass,mu,eta,l,r,a*a,b/a])


def refine(y,chart,scheme,extra,free,limit,offset=None):
    for iteration in range(limit):
        f,j,coeff,scale=sample(y,chart,scheme,extra,free)
        if offset is not None:
            f-=offset
        dx=j.solve(-f).mid()
        if not free:
            dx=column([0,*dx.entries()])
        err=length(dx)
        if not err<100:
            raise ValueError('Newton shift')
        # Keep the mass and squared phase inside the physical chart.
        factor=A(1)
        while not (y[0,0]+factor*dx[0,0]>mass_threshold(7)
                   and y[5,0]+factor*dx[5,0]>y[5,0]/10):
            factor/=2
            if factor<A('0.006'):
                raise ValueError('boundary tangent')
        y=(y+factor*dx).mid()
        if err<1e-32:
            return y
    raise ValueError('iteration limit')


def literal(y,chart):
    mass,mu,eta,l,r,v,u=y.entries()
    scale=transport(mass.mid().str(72,radius=False))[2]
    a=v.sqrt()
    b=a*u
    if chart=='R':
        a,b=b,a
    return dict(n=7,mass=numeral(mass),mu=numeral(mu*scale),eta=numeral(eta*scale),
                kappaL=[numeral(l*scale),numeral(a*scale)],
                kappaR=[numeral(r*scale),numeral(b*scale)])


def equivalent(a,b):
    if abs(float(a['mass'])-float(b['mass']))>=1e-9:
        return False
    def parts(d):
        return ([float(v) for v in (d['mu'],d['eta'],d['kappaL'][0],d['kappaR'][0])],
                [float(d['kappaL'][1]),float(d['kappaR'][1])])
    for va,vb in zip(parts(a),parts(b)):
        scale=max(1e-14,max(map(abs,va)),max(map(abs,vb)))
        diff=min(max(abs(x-sign*y) for x,y in zip(va,vb)) for sign in (1,-1))
        if diff>1e-8*scale:
            return False
    return True


def scan(seeds,limit,output):
    found=[]
    reasons={}
    prepared=0
    trials=0
    for idx,row in enumerate(seeds[:limit]):
        chart,scheme=row['chart'],row['scheme']
        try:
            start=refine(initial(row),chart,scheme,None,False,11)
            prepared+=1
        except (ValueError,ZeroDivisionError) as error:
            key='fixed '+str(error)
            reasons[key]=reasons.get(key,0)+1
            continue
        for extra in (['imag'] if scheme=='low' else ['imag','real']):
            trials+=1
            try:
                y=refine(start,chart,scheme,extra,True,23)
                data=literal(y,chart)
                if any(r['extra']==extra and r['scheme']==scheme and
                       equivalent(data,r['input']) for r in found):
                    continue
                _,_,fourier,_=sample(y,chart,scheme,extra,True)
                cert=certify(data,128)
                info=dict(seed_index=idx,seed_mass=row['mass'],chart=chart,scheme=scheme,
                          extra=extra,input=data,crossings=cert['real_fermi_points'],
                          distinct=cert['all_pair_sums_distinct'],
                          pair_chord=cert['minimum_pair_sum_chord_lower_bound'],
                          abs_fourier_normalized=[numeral(abs(q)) for q in fourier])
                found.append(info)
                print('FOUND',scheme,extra,data['mass'][:14],info['crossings'],flush=True)
            except (ValueError,ZeroDivisionError,ArithmeticError) as error:
                key='free '+str(error)
                reasons[key]=reasons.get(key,0)+1
        if idx%10==0:
            print('progress',idx+1,prepared,len(found),flush=True)
        output.write_text(json.dumps(dict(attempted=idx+1,prepared=prepared,trials=trials,
                                          reasons=reasons,solutions=found),indent=2)+'\n')
    return found


def six_root_ceiling(q,fourier):
    j=7-q
    a=comb(12,j-1)
    b=12*a-comb(12,j)+comb(12,j-2)
    return a*abs(fourier[6])+b*abs(fourier[7])


def reach_offset(y,chart,scheme,extra,offset):
    last_error=None
    for steps in (1,4,16):
        current=y
        try:
            for i in range(1,steps+1):
                current=refine(current,chart,scheme,extra,True,18,
                               offset=offset*(A(i)/steps))
            return current
        except (ValueError,ZeroDivisionError) as error:
            last_error=error
    current=y
    t=0.
    dt=.05
    tangent=None
    for _ in range(170):
        dt=min(dt,1-t)
        if tangent is None:
            _,jac,_,_=sample(current,chart,scheme,extra,True)
            tangent=jac.solve(offset).mid()
        guess=(current+A(dt)*tangent).mid()
        try:
            candidate=refine(guess,chart,scheme,extra,True,18,offset=offset*A(t+dt))
        except (ValueError,ZeroDivisionError) as error:
            last_error=error
            dt/=2
            if dt<1e-7:
                break
            continue
        current=candidate
        t+=dt
        if t==1:
            return current
        tangent=None
        dt=min(.075,1.5*dt)
    raise ValueError(f'last offset fraction {t:.8f} ({last_error})')


def audit(anchors):
    counts=Counter()
    offset_counts=Counter()
    offset_failures=[]
    smallest=None
    rows_out=[]
    for row in anchors:
        chart,scheme,extra=row['chart'],row['scheme'],row['extra']
        y=refine(initial(row),chart,scheme,extra,True,15)
        _,_,fourier,_=sample(y,chart,scheme,extra,True)
        data=literal(y,chart)
        cert=certify(data,144)
        count=cert['real_fermi_points']
        counts[count]+=1
        violations=harmonic_test(data)
        bound=max((A(v['observed_over_necessary_ceiling_lower_bound']) for v in violations),default=A(0))
        if smallest is None or bound<smallest:
            smallest=bound
        rows_out.append(dict(mass=data['mass'][:18],scheme=scheme,extra=extra,crossings=count,
                             largest_harmonic_violation_lower_bound=numeral(bound)))
        # Eight sign choices from the order-eight Hadamard matrix. Each
        # perturbation is half the indicated necessary upper magnitude.
        for k in range(8):
            off=[]
            for j,(q,im) in enumerate(rows(scheme,extra)):
                sign=(-1)**((k & (j+1)).bit_count())
                size=six_root_ceiling(q,fourier)/2
                off.append(sign*size/(y[5,0].sqrt() if im else 1))
            try:
                tilted=reach_offset(y,chart,scheme,extra,column(off))
                try:
                    tilted_cert=certify(literal(tilted,chart),144)
                except ArithmeticError:
                    tilted_cert=certify(literal(tilted,chart),224)
                offset_counts[tilted_cert['real_fermi_points']]+=1
            except (ValueError,ZeroDivisionError,ArithmeticError) as error:
                offset_failures.append(dict(mass=data['mass'][:18],pattern=k,reason=str(error)))
    return dict(precision_bits=ctx.prec,anchors=len(anchors),crossings=dict(counts),
                offset_crossings=dict(offset_counts),offset_failures=offset_failures,
                minimum_of_largest_harmonic_violation_lower_bounds=numeral(smallest),
                closures=rows_out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('seeds',type=Path,nargs='+')
    p.add_argument('--limit',type=int,default=5000)
    p.add_argument('--skip',type=int,default=0)
    p.add_argument('--bits',type=int,default=320)
    p.add_argument('--audit',action='store_true',help='audit saved seven-equation anchors and offsets')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    ctx.prec=args.bits
    if args.audit:
        anchors=json.loads(args.seeds[0].read_text())['anchors']
        result=audit(anchors)
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    else:
        records=[r for f in args.seeds for r in json.loads(f.read_text())['hits']]
        scan(records[args.skip:],args.limit,args.output)
