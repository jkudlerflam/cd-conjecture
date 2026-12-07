"""Certify sixth-harmonic dominance on the literal reciprocal six-bit symbol.

Evaluate all seven cosine extrema directly over rational intervals. Discrete
cosine orthogonality recovers every Laurent coefficient, including det(T).
The determinant signs alone isolate six simple cosines and exhaust its degree.
"""

import argparse
from fractions import Fraction as F
import json
from math import factorial, isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / 'd7_larger_n_20261129' / 'audit'
sys.path.insert(0, str(OLD))
from algebraic_n6 import clock, rounded_hopping
from algebraic_n5 import isolate_chart, round_out
from physical import gaussian_det, onsite_matrix


N = 6


def upwards(value, digits=7):
    """A terminating decimal ≥ the positive rational, including sub-unit values."""
    if not value:
        return '0'
    assert value > 0
    shift = digits-1
    approx = len(str(value.numerator))-len(str(value.denominator))
    shift -= approx
    scale = F(10)**shift
    co = -int((-value*scale)//1)
    return f'{co}e{-shift:+d}'


def downwards(value, digits=7):
    assert value > 0
    shift = digits-1 - len(str(value.numerator))+len(str(value.denominator))
    scale = F(10)**shift
    return f'{int((value*scale)//1)}e{-shift:+d}'


def check(data, bits):
    assert data['n'] == N and data['kappaL'][1] == data['kappaR'][1] == '0'
    a, mu, eta, zeta = (F(data[k]) for k in ('mass','mu','eta','zeta'))
    kl, kr = [list(map(F, data[k])) for k in ('kappaL','kappaR')]
    weights, sr2, weight_error = clock(bits)
    assert a > 0 and a*a > 2+sr2[1]
    t, terr, _ = rounded_hopping(N,a,bits)
    m = onsite_matrix(weights, mu, eta, kl, kr)
    for i in range(N):
        m[i][i] = (m[i][i][0]+zeta*weights[i], F(0))
    # Each cumulative clock profile is a sum of ≤7 primitive weights.
    merr = weight_error*max(7*abs(eta)+abs(zeta),7*(abs(kl[0])+abs(kr[0])))
    denom = 2**bits
    sqrt3lo = F(isqrt(3*denom*denom), denom)
    sqrt3hi = sqrt3lo+F(1,denom)
    assert sqrt3lo**2 < 3 < sqrt3hi**2
    c = (sqrt3lo+sqrt3hi)/4       # midpoint of sqrt(3)/2
    trig_error = (sqrt3hi-sqrt3lo)/4
    half = F(1,2)
    cosines = (1,c,half,0,-half,-c,-1,-c,-half,0,half,c)
    tmax = max(abs(v) for row in t for v in row)
    # For each entry bound |Re dH|+|Im dH|. Use true |cos|,|sin|≤1
    # for the mixed term containing the rational hopping-centre error.
    entry_error = merr+4*terr+4*trig_error*tmax
    values, errors = [], []
    for l in range(7):
        x, y = cosines[l], cosines[(3-l)%12]
        h = [[(m[i][j][0]+x*(t[i][j]+t[j][i]), y*(t[i][j]-t[j][i]))
              for j in range(N)] for i in range(N)]
        det, im = gaussian_det(h)
        assert im == 0
        bound = max(abs(re)+abs(imag) for row in h for re,imag in row)
        det_error = factorial(N)*((bound+entry_error)**N-bound**N)
        values.append(det)
        errors.append(det_error)
    signs = [1 if v>e else -1 if v<-e else 0 for v,e in zip(values,errors)]
    # Endpoint-weighted DCT-I, D=F0+2 sum_{j=1}^6 Fj cos(jk).
    weights = [half,1,1,1,1,1,half]
    fj, ej = [], []
    for j in range(7):
        factors = [cosines[(j*l)%12] for l in range(7)]
        den = 12 if j==6 else 6
        fj.append(sum(w*c*v for w,c,v in zip(weights,factors,values))/den)
        ej.append(sum(w*(e+trig_error*abs(v)) for w,e,v in zip(weights,errors,values))/den)
    lead_lo = abs(fj[6])-ej[6]
    assert lead_lo > 0
    lower, upper = [max(0,abs(v)-e) for v,e in zip(fj,ej)], [abs(v)+e for v,e in zip(fj,ej)]
    dominance_hi = (upper[0]+2*sum(upper[1:6]))/(2*lead_lo)
    alternating = all(a*b == -1 for a,b in zip(signs,signs[1:]))
    other_hi = 2*sum(upper[1:])
    if alternating:
        root_count, proof = 12, 'seven alternating extrema and degree six'
    elif other_hi < lower[0]:
        root_count, proof = 0, 'constant Laurent coefficient dominates'
    else:
        # With partial extrema alternation, convert the certified DCT into
        # interval polynomial coefficients in x, then cover [-1,1] directly.
        polynomials = [[1],[0,1]]
        for _ in range(2,7):
            twice_x = [0]+[2*v for v in polynomials[-1]]
            for i,v in enumerate(polynomials[-2]):
                twice_x[i] -= v
            polynomials.append(twice_x)
        centre, radii = [F(0)]*7, [F(0)]*7
        for j,poly in enumerate(polynomials):
            for i,q in enumerate(poly):
                weight = q if j==0 else 2*q
                centre[i] += weight*fj[j]
                radii[i] += abs(weight)*ej[j]
        coeff = [round_out((v-e,v+e),bits) for v,e in zip(centre,radii)]
        roots, proof = isolate_chart(coeff,24)
        root_count = 2*len(roots)
    return dict(input=data, dyadic_elementary_bits=bits, determinant_endpoint_signs=signs,
                min_abs_endpoint_det_lower=downwards(min(abs(v)-e for v,e in zip(values,errors))),
                positive_mass_gap=True, detT_abs_lower=downwards(lead_lo),
                max_determinant_enclosure_radius_upper=upwards(max(errors)),
                harmonic_abs_ratio_to_F6_upper=[upwards(v/lead_lo) for v in upper[:6]],
                sixth_harmonic_remainder_ratio_upper=upwards(dominance_hi),
                sixth_harmonic_dominates=bool(dominance_hi<1), alternating=alternating,
                certified_simple_reciprocal_fermi_points=root_count, count_argument=proof)


def rounded(value, digits):
    scale = 10**digits
    numerator = round(F(value)*scale)
    whole, fraction = divmod(abs(numerator),scale)
    return f'{"-" if numerator<0 else ""}{whole}.{fraction:0{digits}d}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--bits', type=int, default=240)
    parser.add_argument('--decimals', type=int, nargs='*', default=[])
    args = parser.parse_args()
    data = json.loads(args.input.read_text())
    cases = [('original',data)]
    for digits in args.decimals:
        row = {**data, **{key:rounded(data[key],digits) for key in ('mass','mu','eta','zeta')},
               **{key:[rounded(data[key][0],digits),'0'] for key in ('kappaL','kappaR')}}
        cases.append((str(digits),row))
    result = {}
    for key,row in cases:
        result[key] = check(row,args.bits)
        print(key,result[key]['sixth_harmonic_remainder_ratio_upper'],
              result[key]['certified_simple_reciprocal_fermi_points'],flush=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    main()
