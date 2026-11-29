"""Exact weak real-quadrature lower bounds for two imaginary swaps at Delta=1/16.

Assume neither weak physical field is present and a single swap has the only
nonzero real quadrature. All physical amplitudes are in the tau convention.
Reuse the manager's rational positive-resolvent boxes and exact arithmetic.
"""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'constraints'))
from trace_test import (Box, UNIT, ZERO, clock, det, hopping, inverse, product,
                        second, swap_matrix, trace)


def cofactor(a):
    out = []
    for i in range(3):
        row = []
        for j in range(3):
            minor = [[a[k][l] for l in range(3) if l!=j] for k in range(3) if k!=i]
            signed = det(minor)
            row.append(-signed if (i+j)%2 else signed)
        out.append(row)
    return out


def mixed(a,b):
    return trace(a)*trace(b)-trace(product(a,b))


def main():
    weights,phi = clock(3)
    t = hopping(3,phi+Box.enclose(F(1,16)))
    t_inv = inverse(t)
    b0 = trace(product(t_inv,list(zip(*t))))
    left = product(t_inv,swap_matrix(weights,1,0,True))
    right = product(t_inv,swap_matrix(weights,0,1,True))
    r = -trace(left)/trace(right)
    err = F(6)/trace(right).minabs()
    axis = [[a+r*b for a,b in zip(row,other)] for row,other in zip(left,right)]
    assert b0.lo>0 and second(axis).lo>0
    # Thus the pure-imaginary, no-field lower-harmonic zero has squared
    # Im kL = b0/e2(axis)>0, and Im kR = r*Im kL.
    square = b0/second(axis)
    tc = cofactor(t)
    tc_sum = cofactor([[t[i][j]+t[j][i] for j in range(3)] for i in range(3)])
    cof_mix = [[tc_sum[i][j]-tc[i][j]-tc[j][i] for j in range(3)] for i in range(3)]
    rows = []
    for i,j,floor in ((1,0,325),(0,1,225)):
        physical = swap_matrix(weights,i,j,False)
        real = product(t_inv,physical)
        middle = sum((cof_mix[a][b]*physical[a][b] for a in range(3) for b in range(3)),ZERO)/det(t)
        x_cap = min(F(6)/trace(real).minabs(),F(20)/middle.minabs())
        # If |Im kL|<=lower, the maximum possible real quadratic harmonic
        # is still too small to meet the degree-six first-harmonic bound.
        lower = F(127,200)
        magnitude = (second(real).maxabs()*x_cap**2+second(axis).maxabs()*lower**2
                     +mixed(axis,right).maxabs()*lower*err+second(right).maxabs()*err**2)
        assert b0.minabs()-magnitude>15
        kr_floor = r.minabs()*lower-err
        ratio = kr_floor/x_cap
        assert ratio>floor
        rows.append(dict(real_swap='LL' if i else 'RR',min_abs_Im_kL_proved=str(lower),
                         min_abs_Im_kR_lower_bound_decimal=float(kr_floor),
                         max_abs_real_upper_bound_decimal=float(x_cap),
                         weak_quadrature_ratio_greater_than=floor,
                         sharper_bound_decimal=float(ratio)))
    print(json.dumps(dict(scope='n=3, Delta=1/16, no fields, both imaginary swaps free; '
                               'one nonzero real swap. Fixed stated, unit-walk basis.',
                          pure_imaginary_flat_det_centre=dict(
                              Im_kR_over_Im_kL=float(F(r.lo+r.hi,2*UNIT)),
                              Im_kL_squared=float(F(square.lo+square.hi,2*UNIT))),
                          rows=rows),indent=2))


if __name__=='__main__':
    main()
