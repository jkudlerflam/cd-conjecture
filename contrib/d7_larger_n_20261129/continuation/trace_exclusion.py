"""Exact fixed-mass boxes excluding ten roots near four-Chebyshev-node centres.

The real part of tr(T^-1 M) is independent of both imaginary swaps.
If the ten polynomial zeros are all on the unit circle its absolute
value is at most 10. All centre numbers are exact terminating decimals.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'audit'))
from algebraic_n5 import cubic_clock
from physical import carrier_hopping, clock_controls, inverse


def real_trace_functional(mass):
    weights,bracket,weight_error=cubic_clock(96)
    n=5
    t=carrier_hopping(n,mass)
    inv=inverse(t)
    assert all(sum(t[i][k]*inv[k][j] for k in range(n)) == (i==j)
               for i in range(n) for j in range(n))
    diag=[inv[i][i] for i in range(n)]
    upper=[inv[i][i+1]+inv[i+1][i] for i in range(n-1)]
    p,ell,r=clock_controls(weights)
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    val=[sum(diag),dot(diag,p),dot(upper,ell),dot(upper,r)]
    # The codeword lists p_i,ell_i,r_i sum at most n weights. Each of
    # those weights is known within weight_error of its rational centre.
    err=[F(0),sum(map(abs,diag))*n*weight_error,
         sum(map(abs,upper))*n*weight_error,sum(map(abs,upper))*n*weight_error]
    return val,err


def certified_box(row,centre,spread):
    nominal=sum(x*a for x,a in zip(row,centre))
    error=sum(abs(x)*da for x,da in zip(row,spread))
    abs_trace_lower=abs(nominal)-error
    norm_upper=sum(abs(a)+da for a,da in zip(centre,spread))
    # Signed trace cannot move more than its functional's L1 norm times
    # the real-control max-norm displacement.
    radius=(abs_trace_lower-10)/norm_upper
    assert radius>0
    unit=F(1,10**9)
    rounded=(radius//unit)*unit
    assert abs_trace_lower-norm_upper*rounded>10
    return dict(centre=list(map(str,row)),abs_trace_lower=int(abs_trace_lower),
                L1_functional_norm_strict_upper=int(norm_upper)+1,
                excluded_closed_max_norm_radius=str(rounded),radius_decimal=float(rounded))


def run(anchors):
    report={}
    for smass,rows in anchors['by_mass'].items():
        c,e=real_trace_functional(F(smass))
        literal=[c[1],c[0]-c[1],c[2],c[3]]
        literal_err=[e[1],e[0]+e[1],e[2],e[3]]
        entries=[]
        for v in rows:
            x=list(map(F,v))
            actual=[x[0]+x[1],x[0],x[2],x[3]]
            entries.append(dict(mu_eta_coordinates=certified_box(x,c,e),
                                physical_field_coordinates=certified_box(actual,literal,literal_err)))
        report[smass]=entries
    return dict(scope='Fixed rational mass, the two imaginary swaps unrestricted, four exact real-control centres and displacements in units tau. Each box excludes ten unit-circle roots. Outside is unclassified.',
                necessary_bound='abs(Re tr(T^-1 M)) <= 10',
                physical_field_order=['mu+eta','mu','Re(kappaL)','Re(kappaR)'],anchors=report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--anchors',default=Path(__file__).with_name('anchors5.json'),type=Path)
    p.add_argument('--output',default=Path(__file__).with_name('trace_exclusion.json'),type=Path)
    args=p.parse_args()
    obj=run(json.loads(args.anchors.read_text()))
    args.output.write_text(json.dumps(obj,indent=2)+'\n')
    for mass,entries in obj['anchors'].items():
        print(mass,[(r['mu_eta_coordinates']['radius_decimal'],r['physical_field_coordinates']['radius_decimal']) for r in entries])
