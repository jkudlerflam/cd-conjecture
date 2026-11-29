"""Rational endpoint and operator budget for the first n=4 physical tuple.

The theorem covers the one-particle symbol at port order two with the
charged inverse summed to all conversion orders. See README.md.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations
import json
import math
from pathlib import Path

from candidate_check import assemble, cmul, csum, determinant, polynomial_matrix, pp_sign, read_candidate, scale


def numerical_determinant(m, rows, columns):
    tot = (0,0)
    for seq in permutations(columns):
        inv = sum(i>j for i,j in combinations(seq,2))
        value = ((-1)**inv,0)
        for i,j in zip(rows,seq):
            value = cmul(value,m[i][j])
        tot = csum(tot,value)
    return tot


def endpoint_gap(angles, common_denominator, parameter):
    n = len(angles)
    js = list(range(n))
    values = [[csum(q[0],scale(q[1],parameter),scale(q[2],parameter**2)) for q in row] for row in angles]
    minor = numerical_determinant(values,js,js)
    assert minor[1] == 0
    row_sums = []
    for i in js:
        no_col = [v for v in js if v!=i]
        bound = F(0)
        for j in js:
            no_row = [v for v in js if v!=j]
            value = numerical_determinant(values,no_row,no_col)
            bound += abs(value[0])+abs(value[1])
        row_sums.append(bound)
    return abs(minor[0])/(common_denominator*(1+parameter**2)*max(row_sums))


def lower_chord(intervals,digits):
    centers = []
    radii = []
    for a,b in intervals:
        mid = (a+b)/2
        d = min(abs(a),abs(b)) if a*b>0 else 0
        centers.append(((1-mid*mid)/(1+mid*mid),2*mid/(1+mid*mid)))
        radii.append((b-a)/(1+d*d))
    prods = [(cmul(centers[i],centers[j]),radii[i]+radii[j])
             for i in range(len(centers)) for j in range(i,len(centers))]
    bound = F(2)
    dec = 10**digits
    for (x,r),(y,s) in combinations(prods,2):
        sq = (x[0]-y[0])**2+(x[1]-y[1])**2
        lower = F(math.isqrt(sq.numerator*dec**2//sq.denominator), dec)
        bound = min(bound, lower-r-s)
    return bound


def floor_decimal(x, places):
    base = 10**places
    return F(x.numerator*base//x.denominator,base)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("candidate",type=Path)
    ap.add_argument("green",type=Path)
    ap.add_argument("certified",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    candidate = read_candidate(args.candidate)
    green = next(x for x in json.loads(args.green.read_text()) if x["n"]==4 and F(x["mass"])==2)
    checks = json.loads(args.certified.read_text())
    assert candidate["n"]==4 and F(candidate["carrier_mass"])==2
    assert candidate["physical_controls"]==checks["physical_controls"]
    t = [[(F(a),0) for a in row] for row in green["T"]]
    s = [[(0,0)]*4 for _ in range(4)]
    profiles = [[F(a,12) for a in row] for row in ((11,8,4,1),(8,4,1),(1,4,8))]
    h = assemble(candidate["physical_controls"],profiles,t,s)
    terms, den = polynomial_matrix(*h)
    p = determinant(terms,range(4))
    initial = checks["exact_scalar_and_clock"]["sign_change_brackets"]
    # Approximately <=10^-3 radians to each side. Narrow the chart
    # intervals until all distinct pair products have a positive margin.
    centers = [(F(l)+F(r))/2 for l,r in initial]
    for divisor in (2000,4000,8000,16000,32000,64000):
        widths = [(1+mid*mid)/divisor for mid in centers]
        intervals = [(c-r,c+r) for c,r in zip(centers,widths)]
        assert all(pp_sign(p,a)*pp_sign(p,b)<0 for a,b in intervals)
        assert all(b<c for (_,b),(c,_) in zip(intervals,intervals[1:]))
        chord = lower_chord(intervals,16)
        if chord>0:
            break
    gaps = [[endpoint_gap(terms,den,x) for x in ends] for ends in intervals]
    delta = min(min(v) for v in gaps)
    assert chord>0

    # The quadratic-form geometric tail is sign definite. The 0-particle
    # subtraction costs no extra factor, the one-cell Bloch embedding costs 2.
    y_norm_sq = abs(F(green["unit_port_zero_conversion_scalar"]))
    assert y_norm_sq == F(31067,51480)
    b_squared = 14  # (2+sqrt(3))^2 < 14
    tail_constant = 2*y_norm_sq*b_squared**2
    gmax = F(1,10**8)
    control_box = F(1,10**15)
    error = tail_constant*gmax**2/(1-b_squared*gmax**2)
    # |delta kappa| <= sqrt(2)*eps and ell+r<=1. The row sum is <5*eps.
    while error+5*control_box>=delta:
        gmax /= 2
        error = tail_constant*gmax**2/(1-b_squared*gmax**2)
        if 5*control_box>=delta:
            control_box /= 2
    margin = delta-error-5*control_box
    assert margin>0
    counts = len(intervals)*(len(intervals)+1)//2
    result = dict(candidate=args.candidate.name, normalized_unit="tau=lambda^2 g^2/144; cell momentum",
                  scope="one-particle port^2 symbol with exact-in-g resolvent and literal first-order backgrounds",
                  certified_crossings=8, pair_sums=counts, tangent_half_angle_brackets=[[str(a),str(b)] for a,b in intervals],
                  endpoint_gap_lowers=[list(map(float,v)) for v in gaps],
                  operator_budget_lower_floor=str(floor_decimal(delta,18)),
                  operator_budget_lower_decimal=float(delta), pair_chord_lower_floor=str(floor_decimal(chord,12)),
                  pair_chord_lower_decimal=float(chord), normalized_source_metric_norm_squared=str(y_norm_sq),
                  even_charge_resolvent_B_norm_squared_upper=b_squared,
                  uniform_conversion_error_upper=f"{tail_constant} g^2 / (1-14 g^2)",
                  absolute_conversion_upper=str(gmax), six_control_box_halfwidth=str(control_box),
                  order2_symbol_error_from_conversion_at_max=float(error),
                  strictly_positive_remaining_operator_budget=float(margin),
                  caveat="Many-particle interactions at the same port order, higher port orders, and the microscopic IR remain open.")
    args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
