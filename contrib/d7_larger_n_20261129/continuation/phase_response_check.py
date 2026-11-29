"""Independently check the n=6 two-phase first derivative on the pilot.

Rebuild Decimal Cayley polynomials through direct Hermitian determinants,
then solve each one-dimensional minimax problem by interval feasibility.
The finite directional root displacement is a second derivative check.
"""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path

from chiral6_decimal import poly_at, setup


def five_positive(p):
    outer=list(map(D,('0','.32','.73','1.37','3.08','25')))
    roots=[]
    for a,b in zip(outer,outer[1:]):
        fa=poly_at(p,a)
        assert fa*poly_at(p,b)<0
        for _ in range(160):
            x=(a+b)/2
            if fa*poly_at(p,x)<0:
                b=x
            else:
                a,fa=x,poly_at(p,x)
        roots.append((a+b)/2)
    return roots


def minimax(rows):
    results=[]
    for fixed in (0,1):
        for sign in (1,-1):
            ab=[(r[fixed],sign*r[1-fixed]) for r in rows]
            def admissible(bound):
                low,high=D(1),D('Infinity')
                for a,b in ab:
                    if not b:
                        if abs(a)>bound:
                            return None
                        continue
                    a1,a2=(-bound-a)/b,(bound-a)/b
                    low=max(low,min(a1,a2))
                    high=min(high,max(a1,a2))
                return (low,high) if low<=high else None
            low,high=D(0),2*max(abs(a+b) for a,b in ab)
            for _ in range(180):
                middle=(low+high)/2
                if admissible(middle):
                    high=middle
                else:
                    low=middle
            r=admissible(high)[0]*sign
            u=[D(1),r] if fixed==0 else [r,D(1)]
            if u[0]<0:
                u=[-v for v in u]
            results.append((high,u))
    return min(results,key=lambda z:z[0])


def main(args):
    with localcontext() as ctx:
        ctx.prec=90
        obs=json.loads(args.input.read_text())
        values=list(map(D,[obs['mass'],obs['mu'],obs['eta'],obs['kappaL'][0],obs['kappaR'][0]]))
        polynomial=setup(values)
        zero=D(0)
        p,_=polynomial(zero,zero,zero,False)
        q=five_positive(p)
        def phase_derivatives(step):
            return [[(a-b)/(2*step) for a,b in zip(polynomial(zero,*plus,False)[0],
                         polynomial(zero,*[-v for v in plus],False)[0])]
                    for plus in ([step,zero],[zero,step])]
        phase=phase_derivatives(D('1e-28'))
        check=phase_derivatives(D('1e-32'))
        difference=max(abs(a-b) for r,s in zip(phase,check) for a,b in zip(r,s))
        dp=[j*v for j,v in enumerate(p) if j]
        rows=[[-2*poly_at(g,t)/((1+t*t)*poly_at(dp,t)) for g in phase] for t in q]
        cosines=[D(1),(1+D(5).sqrt())/4,(D(5).sqrt()-1)/4,(1-D(5).sqrt())/4,
                 (-1-D(5).sqrt())/4]
        extrema=[((1-c)/(1+c)).sqrt() for c in cosines]
        endpoint=[[poly_at(g,t)/poly_at(p,t) for g in phase] for t in extrema]
        endpoint.append([g[-1]/p[-1] for g in phase])
        amplitude,u=minimax(rows)
        endpoint_value,endpoint_direction=minimax(endpoint)
        scale=D('1e-22')
        plus=polynomial(zero,scale*u[0],scale*u[1],False)[0]
        minus=polynomial(zero,-scale*u[0],-scale*u[1],False)[0]
        observed=[(a-b)/(scale*(1+t*t)) for t,a,b in zip(q,five_positive(plus),five_positive(minus))]
        predicted=[sum(a*b for a,b in zip(r,u)) for r in rows]
        relative=max(abs(a-b) for a,b in zip(observed,predicted))/amplitude
        assert relative<D('1e-12')
        result=dict(scope='Finite first-derivative checks on the exact real pilot decimals. Both imaginary swaps use actual tau units. Finite-amplitude root survival needs a separate test.',
                    input=obs,positive_root_phase_derivatives=[list(map(str,r)) for r in rows],
                    extrema_relative_determinant_derivatives=[list(map(str,r)) for r in endpoint],
                    minmax_root_direction=list(map(str,u)),root_objective=str(amplitude),
                    minmax_extrema_direction=list(map(str,endpoint_direction)),extrema_objective=str(endpoint_value),
                    cayley_derivative_max_absolute_difference_at_steps_1e28_1e32=str(difference),
                    finite_secant_phase=str(scale),root_displacement_max_relative_error=str(relative))
        args.output.write_text(json.dumps(result,indent=2)+'\n')
        print([float(x) for x in u],float(amplitude),[float(x) for x in endpoint_direction],float(endpoint_value),float(relative))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'audit/input_n6_pilot.json')
    ap.add_argument('--output',type=Path,default=Path(__file__).with_suffix('.json'))
    main(ap.parse_args())
