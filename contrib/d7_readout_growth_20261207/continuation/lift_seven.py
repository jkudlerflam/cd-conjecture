"""Split reciprocal seven-bit roots by one existing LL or RR swap quadrature."""
from decimal import Decimal,localcontext
import argparse
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'d7_seven_bit_retuning_20261203'/'certificate'))
from certify import (chart,determinant_polynomial,hopping,literal,lower_decimal,
                     matrix_at,real_roots,real_value,sign)


def physical(data, t):
    n=data['n']
    w=[2*((i+1)*arb.pi()/(n+2)).sin()**2/(n+2) for i in range(n+1)]
    m=acb_mat(n,n)
    l,r=[acb(*map(literal,data[k])) for k in ('kappaL','kappaR')]
    mu,eta,zeta=[literal(data[k]) for k in ('mu','eta','zeta')]
    for j in range(n):
        m[j,j]=mu+eta*sum(w[j+1:])+zeta*w[j]
        if j<n-1:
            a=l*sum(w[j+2:])+r*sum(w[:j+1])
            m[j,j+1],m[j+1,j]=a,a.conjugate()
    return m,t


def check(data,t,bits=92,residual=False):
    m,t=physical(data,t)
    _,phase,pencil,zero,infinity=chart(m,t)
    poly=determinant_polynomial(pencil,zero,infinity)
    roots,_=real_roots(poly,bits)
    deriv=poly.derivative()
    phase_roots=[phase*acb(1-q*q,2*q)/(1+q*q) for q in roots]
    products=[a*b for a,b in combinations_with_replacement(phase_roots,2)]
    chords=[abs(a-b).lower() for a,b in combinations(products,2)]
    slopes=[deriv(q)/(2*real_value(matrix_at(pencil,q).charpoly()[1])) for q in roots]
    assert data['n']==7 and all(sign(v) for v in slopes)
    report=dict(roots=len(roots),pair_chord=lower_decimal(min(chords)) if chords else None,
                slowest_cell_speed=lower_decimal(min(abs(v).lower() for v in slopes)) if slopes else None)
    if residual:
        assert len(roots)==12
        # F6/F7=Tr(T^-1 M) and Vieta gives the sum of the two residual roots.
        # Self-inversivity pairs them as R*exp(i theta), exp(i theta)/R.
        s=-(t.inv()*m).trace()-sum(phase_roots)
        assert abs(s)>2
        rho=(abs(s)+(abs(s)**2-4).sqrt())/2
        report['remaining_two_moduli']=[(1/rho).str(20),rho.str(20)]
        if all(literal(data[side][1]).is_zero() for side in ('kappaL','kappaR')):
            assert s.imag.contains(0)
            report['seventh_cosine']=(s.real/2).str(22)
    return report


def quantize(data,places):
    with localcontext() as dec:
        dec.prec=95
        unit=Decimal(1).scaleb(-places)
        result=dict(data)
        for key in ('mass','mu','eta','zeta'):
            result[key]=str(Decimal(data[key]).quantize(unit))
        for key in ('kappaL','kappaR'):
            result[key]=[str(Decimal(data[key][0]).quantize(unit)),data[key][1]]
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=HERE/'seven_reciprocal.json')
    p.add_argument('--output',type=Path,default=HERE/'lift_seven.json')
    p.add_argument('--point',type=Path,default=HERE/'seven_chiral.json')
    args=p.parse_args()
    ctx.prec=384
    origin=json.loads(args.input.read_text())
    t=acb_mat(hopping(7,literal(origin['mass'])))
    choices=[]
    best=None
    for side in ('kappaL','kappaR'):
        for exponent in range(13,19):
            for digit in (1,3,7):
                data={**origin,side:[origin[side][0],f'{digit}e-{exponent}']}
                row=check(data,t)
                choices.append(dict(side=side,value=data[side][1],**row))
                if row['roots']==12 and row['pair_chord'] and float(row['pair_chord'])>0:
                    if best is None or float(row['pair_chord'])>best[0]:
                        best=(float(row['pair_chord']),data,row)
    assert best
    data=best[1]
    rounded=[]
    options=[]
    for places in range(14,23):
        q=quantize(data,places)
        row=check(q,acb_mat(hopping(7,literal(q['mass']))))
        rounded.append(dict(places=places,**row))
        if row['roots']==12 and float(row['pair_chord'])>.5*best[0]:
            options.append((q,row))
    member=options[0][0] if options else data
    tc=acb_mat(hopping(7,literal(member['mass'])))
    obs=check(member,tc,residual=True)
    rec={**member,**{side:[member[side][0],'0'] for side in ('kappaL','kappaR')}}
    real_obs=check(rec,tc,residual=True)
    args.point.write_text(json.dumps(member,indent=2)+'\n')
    args.output.write_text(json.dumps(dict(input=args.input.name,candidates=choices,
                                           full_precision_best=best[1],rounding=rounded,
                                           chosen=member,metrics=obs,rounded_reciprocal=real_obs),indent=2)+'\n')
    print(member)
    print(obs)


if __name__=='__main__':
    main()
