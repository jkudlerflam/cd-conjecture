"""Certified common weak-amplitude segments and a generic nonzero-g estimate."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'audit'))
from certify import clock, det, endpoint_gap, literal_reduction, margins, nice_floor, numerator, physical_background
from quadratic_field import bounds


def abs_bounds(v):
    a,b = bounds(v)
    return max(F(0),a,-b), max(-a,b)


def polynomial_in_relative_amplitude(t, m, hopping):
    # For n<=3 the determinant has degree at most 3 in the weak amplitude.
    values = []
    for eps in (0,1,-1,2):
        perturbed = [[((1+eps)*x,(1+eps)*y) for x,y in row] for row in m]
        value, imag = det(numerator(t,perturbed,hopping))
        assert imag==0
        values.append(value)
    v0,v1,vm,v2 = values
    c2 = (v1+vm)/F(2) - v0
    odd = (v1-vm)/F(2)
    c3 = (v2-v0-4*c2-2*odd)/F(6)
    return [v0,odd-c3,c2,c3]


def evaluate(seed):
    inputs = seed['input']
    n,delta = inputs['n'],F(inputs['delta'])
    mass, weights = clock(n)
    scale = F(inputs['scale'])
    if inputs['unit']=='P':
        scale = scale/(weights[0]**2)
    fields = {s:scale*F(x) for s,x in zip('LR',inputs['fields'])}
    swaps = {s:(scale*F(x),scale*F(y)) for s,(x,y) in zip('LR',inputs['swaps'])}
    m,_ = physical_background(n,weights,fields,swaps)
    hopping,_ = literal_reduction(n,mass+delta)
    boxes = [[F(t) for t in b] for b in seed['independent_six_weak_radii']['broad_t_boxes']]
    caps = []
    for a,b in boxes:
        left,right = [polynomial_in_relative_amplitude(t,m,hopping) for t in (a,b)]
        assert -(left[0]*right[0]) > 0
        for coeffs in (left,right):
            caps.append([abs_bounds(coeffs[0])[0],*[abs_bounds(v)[1] for v in coeffs[1:]]])
    def passes(radius):
        return all(c0 > radius*(c1+radius*(c2+radius*c3)) for c0,c1,c2,c3 in caps)
    lo,hi = F(0),F(1)
    for _ in range(30):
        mid = (lo+hi)/2
        if passes(mid):
            lo = mid
        else:
            hi = mid
    relative = nice_floor(lo)
    assert passes(relative)
    # Independently use the generic negative resolvent remainder in the
    # full Fock space. This bound applies at the nominal weak controls.
    gap = min(endpoint_gap(m,hopping,t) for box in boxes for t in box)
    g = F(1,2)
    def finite_q(g):
        return g**2 / (delta**5*(1-(g/delta)**2))
    while g >= delta or 2*finite_q(g) >= gap:
        g /= 2
    root,pair = margins(boxes)
    assert min(root,pair)>0
    return dict(seed=seed['seed'], common_relative_halfwidth=str(relative),
                generic_abs_g_max=str(g), certified_endpoint_gap_tau_floor=str(nice_floor(gap)),
                bloch_shift_tau_at_max=float(2*finite_q(g)),
                nonquadratic_two_cell_tau_upper_at_max=float((2*n+1)*finite_q(g)),
                common_pair_chord_floor=str(nice_floor(pair)))


if __name__=='__main__':
    seeds=json.loads((HERE/'audit'/'roots.json').read_text())
    print(json.dumps([evaluate(seed) for seed in seeds],indent=2))
