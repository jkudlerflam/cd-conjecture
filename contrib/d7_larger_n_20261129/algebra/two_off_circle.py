"""A Laurent-coefficient condition for ten roots out of twelve at the n=6 mass."""
from fractions import Fraction as F
from math import comb, ceil
import argparse
import json
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE/'audit'))
from algebraic_n5 import coefficient_enclosures
from algebraic_n6 import clock, rounded_hopping
from physical import onsite_matrix
from certify import lagrange_basis


def binomial(n, j):
    return comb(n,j) if 0 <= j <= n else 0


def laurent_interval(p, n, j, part):
    """Coefficient of z^(2n-j) in (z+1)^(2n) P((z-1)/(i*(z+1))) / 4^n."""
    lo = hi = F(0)
    for k, box in enumerate(p):
        # (-i)^k times the coefficient in (z-1)^k (z+1)^(2n-k).
        phase = (1,0,-1,0)[k%4] if part == 're' else (0,-1,0,1)[k%4]
        w = phase*sum((-1)**h*binomial(k,h)*binomial(2*n-k,j-h) for h in range(j+1))
        a,b = sorted(w*x for x in box)
        lo += a
        hi += b
    return lo/(4**n),hi/(4**n)


def abs_bounds(box):
    a,b=box
    return (min(abs(a),abs(b)) if a*b>0 else F(0)),max(abs(a),abs(b))


def proof():
    n=6
    d=json.loads((BASE/'audit/input_n6_pilot.json').read_text())
    m=F(d['mass'])
    t, terr, _=rounded_hopping(n,m,320)
    w, _, err=clock(320)
    mu,eta=F(d['mu']),F(d['eta'])
    kl,kr=F(d['kappaL'][0]),F(d['kappaR'][0])
    results=[]
    for side in ('RR','LL'):
        parts={}
        for y in (0,1,2,3):
            li,ri=(F(y),F(0)) if side=='LL' else (F(0),F(y))
            matrix=onsite_matrix(w,mu,eta,(kl,li),(kr,ri))
            total=2*terr+7*err*(abs(eta)+2*(abs(kl)+abs(kr)+abs(li)+abs(ri)))
            p,_=coefficient_enclosures(t,matrix,total,288)
            for j in range(7):
                for part in ('re','im'):
                    parts[(y,j,part)]=laurent_interval(p,n,j,part)
        a0=abs_bounds(parts[0,0,'re'])[1]
        c=abs_bounds(parts[0,1,'re'])[1]
        a=abs_bounds(parts[1,1,'im'])[1]
        b=abs_bounds(parts[1,2,'im'])[0]
        gap=b-10*a
        record=dict(side=side,second_to_first_imag_response_lower=float(b/a),
                    detT_abs_upper=str(a0),first_real_abs_upper=str(c),
                    first_imag_slope_abs_upper=str(a),second_imag_slope_abs_lower=str(b))
        if gap>0:
            cap=F(ceil((146*a0+10*c)/gap*10**32),10**32)
            record['successive_ceilings'] = [dict(j=2, upper=str(cap), decimal=float(cap))]
            for j in range(3,7):
                # Im A_j(y)/y is an even polynomial of degree <=4 in y.
                coefficients = [[F(0),F(0)] for _ in range(3)]
                for z,basis in zip((1,2,3),lagrange_basis([F(1),F(4),F(9)])):
                    left,right=parts[z,j,'im']
                    for h, factor in enumerate(basis):
                        low,high=sorted((factor*left/z,factor*right/z))
                        coefficients[h][0]+=low
                        coefficients[h][1]+=high
                response=abs_bounds(coefficients[0])[0]-sum(
                    cap**(2*h)*abs_bounds(coefficients[h])[1] for h in (1,2))
                factor=binomial(10,j-1)
                gap=response-factor*a
                if gap>0:
                    trial=((binomial(10,j)+10*factor+binomial(10,j-2))*a0+factor*c)/gap
                    if trial<cap:
                        cap=F(ceil(trial*10**32),10**32)
                        record['successive_ceilings'].append(dict(j=j, upper=str(cap), decimal=float(cap)))
            record.update(phase_abs_ceiling=str(cap),phase_abs_ceiling_decimal=float(cap))
        results.append(record)
    return dict(physical_source='audit/input_n6_pilot.json',unit_roots_required=10,rows=results)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-o',type=Path)
    args=parser.parse_args()
    out=json.dumps(proof(),indent=2)+'\n'
    if args.o:
        args.o.write_text(out)
    else:
        print(out,end='')
