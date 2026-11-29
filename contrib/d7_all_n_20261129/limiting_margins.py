"""Exact root and pair-product margins of the common four-crossing shape."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
from math import isqrt


def rational_sign(value):
    return (value > 0) - (value < 0)


def quartic_sign(v):
    # (1+v²)² times 4(cos(k)-cos(pi/5))(cos(k)+1/2) + sin(k)/16.
    # z=(1+iv)/(1-iv), cos(pi/5)=(1+sqrt(5))/4.
    v2 = v*v
    factor = (3-v2)/2
    rational = (3-5*v2)*factor + v*(1+v2)/8
    radical = -(1+v2)*factor
    if rational*radical >= 0:
        return rational_sign(rational+radical)
    return rational_sign(rational)*rational_sign(rational*rational-5*radical*radical)


def isolate(lo, hi):
    sign = quartic_sign(lo)
    assert sign != 0 and quartic_sign(hi) == -sign
    for _ in range(38):
        mid = (lo+hi)/2
        current = quartic_sign(mid)
        if current == 0:
            return mid, mid
        if current == sign:
            lo = mid
        else:
            hi = mid
    return lo, hi


def product(x, y):
    return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def margin(discs):
    scale = 10**11
    lower = []
    for (a,r), (b,s) in combinations(discs, 2):
        squared = sum((x-y)**2 for x,y in zip(a,b))*scale**2
        length_floor = F(isqrt(squared.numerator//squared.denominator), scale)
        lower.append(length_floor-r-s)
    return min(lower)


def main():
    brackets = [(-2,-1), (F(-1,2),F(-1,10)), (F(1,10),F(1,2)), (1,2)]
    boxes = [isolate(F(a), F(b)) for a,b in brackets]
    discs = []
    for a,b in boxes:
        center = (a+b)/2
        z = ((1-center**2)/(1+center**2), 2*center/(1+center**2))
        # |dz/dv| = 2/(1+v²) <= 2. All exact circle centers have unit modulus.
        assert sum(x*x for x in z) == 1
        discs.append((z,b-a))
    products = [(product(z,w),r+s) for (z,r),(w,s) in combinations_with_replacement(discs,2)]
    root_gap, pair_gap = margin(discs), margin(products)
    assert root_gap > F(1175,1000) and pair_gap > F(477,10000)
    result = {
        'shape': '4(cos k - cos(pi/5))(cos k + 1/2) + sin k / 16',
        'four_simple_roots': 'Four disjoint sign brackets saturate the quartic degree; k=pi has positive determinant.',
        'tangent_half_angle_intervals': [[str(a),str(b)] for a,b in boxes],
        'distinct_root_chord_lower_bound': str(root_gap),
        'ten_unordered_pair_product_chord_lower_bound': str(pair_gap),
        'distinct_root_chord_lower_bound_decimal': float(root_gap),
        'ten_product_chord_lower_bound_decimal': float(pair_gap),
    }
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
