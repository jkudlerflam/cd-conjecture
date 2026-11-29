#!/usr/bin/env python3
"""Independent n=3 path4 scalar reconstruction by polynomial inversion.

Optional candidate: JSON with M_real, M_imag as rational 3x3 string
arrays and tangent_brackets as rational 6x2 strings. Its leading band
can then be certified without importing the researcher's implementation.
"""

from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import itertools
import json
import math
import time

from team_a_exact import mm, interval_product, interval_add, interval_subtract, unit_circle_box, complex_box_product, value


def p_add(a, b):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def p_mul(a, b):
    out = [0] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def cq(a, b=0):
    return F(a), F(b)


def q_add(a, b):
    return a[0]+b[0], a[1]+b[1]


def q_mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def q_scale(s, a):
    return s*a[0], s*a[1]


def q_poly_mul(a, b):
    out = [cq(0)] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = q_add(out[i+j], q_mul(x, y))
    return out


def path4():
    y = [-4, 1]
    y2 = p_mul(y, y)
    y4 = p_mul(y2, y2)
    poly = p_mul(p_mul(p_mul(y, p_add(y2, [-1])), p_add(y2, [-5])),
                 p_add(p_add(y4, [-12*x for x in y2]), [16]))
    dim = 16
    ident = [[int(i == j) for j in range(dim)] for i in range(dim)]
    k = [[4*int(i == j)
          - int(i//4 == j//4 and abs(i%4-j%4) == 1)
          - int(i%4 == j%4 and abs(i//4-j//4) == 1)
          for j in range(dim)] for i in range(dim)]
    powers = [ident]
    for _ in range(9):
        powers.append(mm(powers[-1], k))
    assert all(sum(poly[r]*powers[r][i][j] for r in range(10)) == 0
               for i in range(dim) for j in range(dim))
    inverse = [[-F(sum(poly[p+1]*powers[p][i][j] for p in range(9)), poly[0])
                for j in range(dim)] for i in range(dim)]
    assert mm(k, inverse) == ident
    source = [row[12] for row in inverse]
    t = [[-2*sum(source[4*i+b]*inverse[4*i+b][4*a+j]*source[4*a+j]
                for a in range(4) for b in range(4)) for j in range(3)] for i in range(3)]
    expected = [[F(-29114923,28749600000),F(-9838709,9583200000),F(-5117509,9583200000)],
                [F(-53812309,9583200000),F(-69800369,14374800000),F(-32305769,14374800000)],
                [F(-205185509,9583200000),F(-187880969,14374800000),F(-69800369,14374800000)]]
    assert t == expected
    return t, poly


def determinant_polynomial(t, m):
    mat = [[[q_add(m[i][j], cq(t[i][j]+t[j][i])),
             cq(0, 2*(t[i][j]-t[j][i])),
             q_add(m[i][j], cq(-t[i][j]-t[j][i]))]
            for j in range(3)] for i in range(3)]
    determinant = [cq(0)] * 7
    for perm in itertools.permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1,3))
        product = q_poly_mul(q_poly_mul(mat[0][perm[0]], mat[1][perm[1]]), mat[2][perm[2]])
        for p, coefficient in enumerate(product):
            determinant[p] = q_add(determinant[p], q_scale((-1)**inversions, coefficient))
    assert all(imag == 0 for _, imag in determinant)
    return [real for real, _ in determinant][::-1]


def verify_candidate(t, candidate):
    if "M" in candidate:
        mr, mi = candidate["M"]["real"], candidate["M"]["imag"]
        brackets = candidate["coarse_t_brackets"]
        assert t == [[F(x) for x in row] for row in candidate["T"]]
    else:
        mr, mi = candidate["M_real"], candidate["M_imag"]
        brackets = candidate["tangent_brackets"]
    m = [[cq(mr[i][j], mi[i][j]) for j in range(3)] for i in range(3)]
    assert all(m[i][j] == (m[j][i][0],-m[j][i][1]) for i in range(3) for j in range(3))
    assert m[0][2] == cq(0)
    assert q_add(m[0][0],m[2][2]) == q_scale(2,m[1][1])
    matched = m[0][1] == m[1][2]
    coefficients = determinant_polynomial(t,m)
    if "polynomial_coefficients_low_to_high" in candidate:
        assert coefficients[::-1] == [F(x) for x in candidate["polynomial_coefficients_low_to_high"]]
    assert coefficients[0] != 0
    roots = []
    for lo_s, hi_s in brackets:
        lo,hi=F(lo_s),F(hi_s)
        lv,hv=value(coefficients,lo),value(coefficients,hi)
        assert lo < hi and lv*hv < 0
        for _ in range(48):
            mid=(lo+hi)/2
            mv=value(coefficients,mid)
            assert mv != 0
            if lv*mv < 0:
                hi,hv=mid,mv
            else:
                lo,lv=mid,mv
        roots.append((lo,hi))
    roots.sort()
    assert len(roots)==6 and all(roots[i][1] < roots[i+1][0] for i in range(5))
    zboxes=[unit_circle_box(lo,hi) for lo,hi in roots]
    pairs=list(itertools.combinations_with_replacement(range(6),2))
    products=[complex_box_product(zboxes[i],zboxes[j]) for i,j in pairs]
    margins=[]
    failures=[]
    for i,j in itertools.combinations(range(21),2):
        coordinate_distances=[max(F(0),products[i][axis][0]-products[j][axis][1],
                                  products[j][axis][0]-products[i][axis][1]) for axis in (0,1)]
        distance=max(coordinate_distances)
        margins.append(distance)
        if distance <= 0:
            failures.append([pairs[i],pairs[j]])
    derivative = [(6-i)*coefficients[i] for i in range(6)]
    mnorm = max(sum(abs(z[0])+abs(z[1]) for z in row) for row in m)
    tnorm = max(max(sum(abs(x) for x in row) for row in t),
                max(sum(abs(t[i][j]) for i in range(3)) for j in range(3)))
    hnorm = mnorm+2*tnorm
    velocity_bounds=[]
    for lo,hi in roots:
        interval=(F(0),F(0))
        for c in derivative:
            interval=interval_add(interval_product(interval,(lo,hi)),(c,c))
        assert interval[0]*interval[1] > 0
        dp_lower=min(abs(x) for x in interval)
        umax_squared=max(lo*lo,hi*hi)
        velocity_bounds.append(dp_lower/(2*(1+umax_squared)**2*hnorm**2))
    if not failures:
        assert min(margins)>F(1,40)
    assert min(velocity_bounds)>F(1,10_000_000)
    coarse_roots=[(F(lo),F(hi)) for lo,hi in brackets]
    endpoint_margin=min(abs(value(coefficients,u))/(1+u*u)**3 for box in coarse_roots for u in box)
    uniform_norm=max(sum(abs(m[i][j][0])+abs(m[i][j][1])+abs(t[i][j])+abs(t[j][i])
                         for j in range(3)) for i in range(3))
    perturbation_radius=min(uniform_norm/2,endpoint_margin/(14*uniform_norm**2))
    coarse_z=[unit_circle_box(lo,hi) for lo,hi in coarse_roots]
    coarse_products=[complex_box_product(coarse_z[i],coarse_z[j]) for i,j in pairs]
    coarse_margin=min(max(max(F(0),coarse_products[i][axis][0]-coarse_products[j][axis][1],
                               coarse_products[j][axis][0]-coarse_products[i][axis][1]) for axis in (0,1))
                      for i,j in itertools.combinations(range(21),2))
    assert coarse_margin>F(1,40)
    robustness=dict(endpoint_determinant_margin=str(endpoint_margin),
                    endpoint_determinant_margin_decimal=float(endpoint_margin),
                    uniform_symbol_norm_bound=str(uniform_norm),
                    uniform_symbol_norm_bound_decimal=float(uniform_norm),
                    sufficient_uniform_symbol_perturbation_radius=str(perturbation_radius),
                    sufficient_uniform_symbol_perturbation_radius_decimal=float(perturbation_radius),
                    coarse_pair_chord_lower_bound=str(coarse_margin),
                    coarse_pair_chord_lower_bound_decimal=float(coarse_margin),
                    hypotheses="Hermitian 3x3 nearest-neighbour symbols; operator norm difference uniform in k strictly smaller than radius; sufficient radius, not required precision")
    return dict(accessible_controls="matched" if matched else "independent LL/RR",
                determinant_descending=[str(x) for x in coefficients],
                six_simple_real_roots_exact=True,
                tangent_boxes=[[str(lo),str(hi)] for lo,hi in roots],
                root_angles_decimal=[2*math.atan(float((lo+hi)/2)) for lo,hi in roots],
                pair_products_all_distinct_exact=not failures,
                pair_box_failures=failures,
                pair_chord_lower_bound=str(min(margins)),
                pair_chord_lower_bound_decimal=float(min(margins)),
                simple_pair_chord_bound="1/40" if not failures else None,
                speed_lower_bound=str(min(velocity_bounds)),
                speed_lower_bound_decimal=float(min(velocity_bounds)),
                simple_speed_lower_bound="1/10000000",
                speed_units="leading weak energy times inverse cell momentum; physical-site speed is 4 W times this number",
                robustness=robustness)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--candidate",type=Path)
    ap.add_argument("--output",type=Path,default=Path(__file__).with_name("n3_exact.json"))
    args=ap.parse_args()
    started=time.perf_counter()
    t,poly=path4()
    result=dict(status="polynomial resolvent and exact T checks passed",n=3,mass=2,
                minimal_polynomial_ascending=poly,
                T=[[str(x) for x in row] for row in t],
                source_visibility="(3-sqrt(5))/40",
                scope="finite leading scalar coefficient; no microscopic CFT claim")
    if args.candidate:
        result["candidate_source"] = str(args.candidate)
        result["candidate_sha256"] = hashlib.sha256(args.candidate.read_bytes()).hexdigest()
        if args.candidate.name == "team_a_seed7_n3_20261128.json":
            result["original_peer_source"] = "contrib/unbounded_smaller_d_20261128/candidate_checks/exact_seed7_n3.json"
            result["original_peer_sha256"] = "3c550433d31aa221804134f0fc160826972e6394dfef47285e5c18f2543558cc"
            assert result["candidate_sha256"] == result["original_peer_sha256"]
        result["candidate_certificate"] = verify_candidate(t,json.loads(args.candidate.read_text()))
        result["status"] = "exact T, six simple roots, 21 pair products and positive velocity certificate passed"
        Path(__file__).with_name("n3_robustness.json").write_text(json.dumps(result["candidate_certificate"]["robustness"],indent=2)+"\n")
    result["elapsed_seconds"]=time.perf_counter()-started
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"status":result["status"],"output":str(args.output),
                      "runtime_seconds":result["elapsed_seconds"]},indent=2))


if __name__=="__main__":
    main()
