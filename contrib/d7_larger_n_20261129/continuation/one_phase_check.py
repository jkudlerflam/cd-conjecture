"""Check the manager's two-off-circle ceiling through direct 16-point Fourier sums.

This high-precision check works in unit-circle z and never converts a
Cayley polynomial to complex Laurent coefficients. The exact rational
inequalities and directed intervals remain in ../algebra/two_off_circle.py.
"""
import argparse
from decimal import Decimal as D,localcontext
from math import comb
import json
from pathlib import Path

from chiral6_decimal import hermitian_det
from refine6_decimal import carrier,generators


def choose(j):
    return comb(10,j) if 0<=j<=10 else 0


def direct_table(values,phase_axis):
    t,_=carrier(values[0])
    gen=generators()
    m=[[sum(x*g[i][j] for x,g in zip(values[1:],gen)) for j in range(6)] for i in range(6)]
    c,s=(2+D(2).sqrt()).sqrt()/2,(2-D(2).sqrt()).sqrt()/2
    roots=[(D(1),D(0))]
    for _ in range(15):
        x,y=roots[-1]
        roots.append((c*x-s*y,s*x+c*y))
    def fourier(beta):
        vals=[]
        for x,y in roots:
            mat=[[(m[i][j]+x*(t[i][j]+t[j][i]),
                   y*(t[i][j]-t[j][i])+(1 if i<j else -1)*beta*gen[phase_axis][i][j])
                  for j in range(6)] for i in range(6)]
            vals.append(hermitian_det(mat))
        return [(sum(v*roots[(j*(6-a))%16][0] for j,v in enumerate(vals))/16,
                -sum(v*roots[(j*(6-a))%16][1] for j,v in enumerate(vals))/16) for a in range(7)]
    return fourier


def independent_ceiling(values,axis):
    fourier=direct_table(values,axis)
    eps=D('1e-27')
    plus,minus=fourier(eps),fourier(-eps)
    deriv=[(a[1]-b[1])/(2*eps) for a,b in zip(plus,minus)]
    base=fourier(D(0))
    one,two=fourier(D(1)),fourier(D(2))
    lead,first=abs(base[0][0]),abs(base[1][0])
    a,b=abs(deriv[1]),abs(deriv[2])
    assert b>10*a
    cap=(146*lead+10*first)/(b-10*a)
    stages=[]
    for j in range(3,7):
        # For j<=6, Im A_j/y = l+c y^2+d y^4. Obtain l directly
        # from a symmetric infinitesimal probe, then c,d using y=1,2.
        l=deriv[j]
        v1,v4=one[j][1]-l,two[j][1]/2-l
        d=(v4-4*v1)/12
        c=v1-d
        floor=abs(l)-cap**2*abs(c)-cap**4*abs(d)
        den=floor-choose(j-1)*a
        if den>0:
            bound=((choose(j)+10*choose(j-1)+choose(j-2))*lead+choose(j-1)*first)/den
            if bound<cap:
                cap=bound
        stages.append(dict(j=j,slope=str(l),odd_response_floor=str(floor),
                           minus_binomial_first_slope=str(den),cap=str(cap)))
    return dict(side='LL' if axis==2 else 'RR',A0=str(lead),real_A1_abs=str(first),
                Im_A1_slope=str(deriv[1]),Im_A2_slope=str(deriv[2]),stages=stages,
                final_ceiling_decimal=str(cap))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'audit/input_n6_pilot.json')
    p.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
    args=p.parse_args()
    data=json.loads(args.input.read_text())
    with localcontext() as ctx:
        ctx.prec=105
        values=list(map(D,[data['mass'],data['mu'],data['eta'],data['kappaL'][0],data['kappaR'][0]]))
        checks=[independent_ceiling(values,a) for a in (3,2)]
        assert abs(D(checks[0]['final_ceiling_decimal'])-D('4.350295029687588e-12'))<D('2e-27')
        assert abs(D(checks[1]['final_ceiling_decimal'])-D('3.833741459212412e-11'))<D('2e-26')
    args.output.write_text(json.dumps(dict(scope='Independent direct 16-angle Fourier derivative and ceiling check on the exact pilot decimals. This is a numerical verification of the separate rigorous interval proof.',rows=checks),indent=2)+'\n')
    for r in checks:
        print(r['side'],r['stages'][2]['slope'],r['stages'][2]['minus_binomial_first_slope'],r['final_ceiling_decimal'])
