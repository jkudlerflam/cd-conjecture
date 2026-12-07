"""Bound original imaginary swap amplitudes across a real-control neighborhood."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'sparse'))
from deletion import check_physical, harmonics, parameter_rows
sys.path.insert(0,str(ROOT/'phases'))
from phase_bound import bounds, coefficients as evaluate_fourier, cover, ctx, degree, interval
from phase_plane import center
from flint import arb


def component_screen(f,hs):
    for j in (4,3,2,1,0):
        cap=sum(m*abs(f[r]).upper()*hs[degree(j)-degree(r)].upper()
                for r,m in zip((5,6,7),bounds(j)))
        # The Fourier coefficient can have a tightly determined imaginary
        # part alongside a wide interval on its real part.
        if abs(f[j].imag)>cap or abs(f[j].real)>cap or abs(f[j])>cap:
            return str(j)
    return None


def axis_cover(tables, axis, inner, outer):
    # The unrestricted two-phase proof has already covered (outer,infinity).
    # Conjugating both swaps makes the remaining free coordinate nonnegative.
    queue=[(inner,outer,0)]
    measure=F(0)
    leaves=0
    max_depth=0
    while queue:
        a,b,depth=queue.pop()
        xy=[arb(0),arb(0)]
        xy[axis]=interval(a,b)
        f,hs=evaluate_fourier(tables,arb(1),*xy)
        if component_screen(f,hs) is not None:
            measure+=b-a
            leaves+=1
            max_depth=max(max_depth,depth)
            continue
        if depth>=34:
            raise ArithmeticError(f'Unresolved single-phase slice {axis} at {a}..{b}')
        mid=(a+b)/2
        queue.extend([(a,mid,depth+1),(mid,b,depth+1)])
    assert measure==outer-inner
    return dict(abs_phase_at_most=str(inner),leaves=leaves,maximum_depth=max_depth)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--real-width',default='0.0002')
    ap.add_argument('--left',type=F,default=F('1.3e-6'))
    ap.add_argument('--right',type=F,default=F('7e-6'))
    ap.add_argument('--only-left',type=F,default=F('2.5e-7'))
    ap.add_argument('--only-right',type=F,default=F('1.3e-6'))
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    assert F(args.real_width)>=0 and min(args.left,args.right)>0
    ctx.prec=320
    seed=center()
    fields=[str(Decimal(seed['mu'])+Decimal(seed['eta'])),seed['mu'],
            seed['kappaL'][0],seed['kappaR'][0]]
    coefficients=harmonics(seed['mass'])
    checks=check_physical(coefficients,seed['mass'])
    phase=parameter_rows(coefficients,fields,[args.real_width]*4,[4,5])
    tables=[]
    for j,table in enumerate(phase):
        rows=[]
        for ((a,b),imaginary),value in table.items():
            assert imaginary==(a+b)%2
            # At degree 7 the imaginary term is a determinant of an
            # odd-dimensional antisymmetric matrix. F0 is also real.
            if a+b>degree(j) or (j==0 and imaginary):
                assert value.contains(0)
            else:
                rows.append((a,b,value))
        tables.append(rows)
    domain=tuple(map(F,(0,1,-1,1)))
    records={}
    for chart in ('left','right','center'):
        # With local_scale=0, every exclusion uses the ten-root coefficient
        # bounds. The permitted small window at the origin is kept.
        records[chart]=cover(tables,None,chart,domain,(args.left,args.right),110,0,F(0),
                             coefficient_screen=component_screen)
    bg=abs(F(fields[1]))-F(args.real_width)
    limits=[args.left,args.right]
    singles=[args.only_left,args.only_right]
    assert all(0<x<=y for x,y in zip(singles,limits))
    axes=[axis_cover(tables,i,x,y) for i,(x,y) in enumerate(zip(singles,limits))]
    universal=max(min(limits),*singles)
    floors=dict(both_imaginary_nonzero=str(bg/min(limits)),
                any_55_distinct_pairs=str(bg/universal))
    result=dict(mass=seed['mass'],literal_real_coordinates=fields,
                independent_real_halfwidth=args.real_width,ten_roots_require_abs_imaginary_at_most=
                [str(args.left),str(args.right)],axes=axes,weak_real_spread_lower=floors,
                precision_bits=ctx.prec,independent_physical_grid_checks=checks,charts=records)
    encoded=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(encoded)
    print(encoded,end='')


if __name__=='__main__':
    main()
