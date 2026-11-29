"""Certify the sparse two-flavour example from the exact seven-state scalar path."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import atan, ceil, floor, isqrt
from pathlib import Path
import json
import sys

BASE = Path(__file__).resolve().parent
PRIOR = BASE.parents[1] / 'unbounded_smaller_d_20261128' / 'compression_rules'
sys.path.insert(0, str(PRIOR))
from exact_seed7 import scalar_hopping


@dataclass(frozen=True)
class I:
    lo: F
    hi: F

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return I(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        values = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(values), max(values))

    def __truediv__(self, other):
        assert other.lo * other.hi > 0
        return self * I(1 / other.hi, 1 / other.lo)

    def sign(self):
        if self.lo > 0:
            return 1
        if self.hi < 0:
            return -1
        raise ArithmeticError('interval contains zero')


def around(x, width=F(0)):
    return I(F(x)-width, F(x)+width)


def path_entries(mass_width):
    den = 10**21
    lo = F(isqrt(2*den*den), den)
    hi = lo + F(1, den)
    assert lo**2 < 2 < hi**2
    # R is entrywise nonnegative and R'=-2 R². T is a sum of negative
    # products of three R entries, so both interval endpoints are inclusive.
    a = scalar_hopping(2, lo + F(1,2) - mass_width)
    b = scalar_hopping(2, hi + F(1,2) + mass_width)
    return [[I(x,y) for x,y in zip(r,s)] for r,s in zip(a,b)]


def circle(q):
    return (1-q*q)/(1+q*q), 2*q/(1+q*q)


def trig_box(q):
    assert q.lo >= 0
    a,b = circle(q.lo), circle(q.hi)
    return I(b[0],a[0]), I(min(a[1],b[1]), F(1) if q.lo<=1<=q.hi else max(a[1],b[1]))


def entries(t, q, weak_width):
    c,s = trig_box(q)
    ur = F(2,27)
    # Left/right fields can vary independently. Each projected entry is a
    # convex combination. Each of the two swap weights is 1/4 at n=2.
    d0 = around(ur/4, weak_width) + around(2)*t[0][0]*c
    d1 = around(3*ur/4, weak_width) + around(2)*t[1][1]*c
    real = around(ur/4, weak_width/2) + (t[0][1]+t[1][0])*c
    imag = around(ur/32, weak_width/2) + (t[0][1]-t[1][0])*s
    return d0,d1,real,imag


def det_at(t, q, width=F(0)):
    a,b,x,y=entries(t, around(q), width)
    return a*b-x*x-y*y


def eigenvalue_slope(t,q):
    a,b,x,y=entries(t,q,F(0))
    c,s=trig_box(q)
    derivative=around(-2)*s*(t[0][0]*b+t[1][1]*a-(t[0][1]+t[1][0])*x)
    derivative=derivative-around(2)*y*(t[0][1]-t[1][0])*c
    return derivative/(a+b)


def refine(t, q):
    lo,hi = q.lo,q.hi
    left = det_at(t,lo).sign()
    for _ in range(35):
        mid=(lo+hi)/2
        if det_at(t,mid).sign() == left:
            lo=mid
        else:
            hi=mid
    return I(lo,hi)


def chord_lower(brackets):
    # Unit-circle chord from the midpoint is <= half of the q width times
    # max 2/(1+q²). A unit-product error is bounded by the sum of its radii.
    discs=[(circle((q.lo+q.hi)/2),(q.hi-q.lo)/(1+q.lo**2)) for q in brackets]
    pairs=[]
    for ((a,b),r),((c,d),s) in combinations_with_replacement(discs,2):
        pairs.append(((a*c-b*d,a*d+b*c),r+s))
    den=10**18
    lower=F(2)
    for (((a,b),r),((c,d),s)) in combinations(pairs,2):
        dist2=(a-c)**2+(b-d)**2
        estimate=F(isqrt(dist2.numerator*den**2//dist2.denominator),den)
        lower=min(lower,estimate-r-s)
    assert lower>0
    return lower


BRACKETS=[I(F(a), F(b)) for a,b in [('0.146','0.173'),('0.474','0.506'),('2.505','2.700'),('3.781','4.204')]]


def main():
    weak=F(1,10**6)
    mass=F(1,10**6)
    expanded=path_entries(mass)
    signs=[]
    margins=[]
    for q in BRACKETS:
        endpoints=[det_at(expanded,x,weak) for x in (q.lo,q.hi)]
        signs.append([x.sign() for x in endpoints])
        assert signs[-1][0]*signs[-1][1]==-1
        margins.extend(min(abs(x.lo),abs(x.hi)) for x in endpoints)
    # (1+q²)^2 det h(k) has degree <=4. Four strict disjoint sign changes
    # already force degree four, simplicity, and the absence of a pi root.
    central=path_entries(F(0))
    roots=[refine(central,q) for q in BRACKETS]
    slopes=[eigenvalue_slope(central,q) for q in roots]
    assert all(v.sign() for v in slopes)
    out={
        'literal_parameters':{'n':2,'nu':'1/2','Delta':'1/2','K':0,'U':'lambda^2 g^2 / 216',
                              'uL':0,'uR':'U','kappaL':'U(1+i/8)','kappaR':0},
        'hopping_mass':'sqrt(2)+1/2','normalized_energy_unit_tau':'lambda^2 g^2 / 16',
        'central_q_intervals':[[str(q.lo),str(q.hi)] for q in roots],
        'central_k_cell_momenta':[2*atan(float((q.lo+q.hi)/2)) for q in roots],
        'central_v_intervals_tau_units_rounded_out_1e-12':[
            [floor(v.lo*10**12)/10**12, ceil(v.hi*10**12)/10**12] for v in slopes],
        'central_pair_chord_lower_rounded_down':int(chord_lower(roots)*10**12)/10**12,
        'independent_box':{'Delta_absolute_halfwidth':str(mass),'six_normalized_weak_control_halfwidth':str(weak),
                           'weak_coordinates':['uL','uR','Re kappaL','Im kappaL','Re kappaR','Im kappaR'],
                           'brackets_q':[[str(q.lo),str(q.hi)] for q in BRACKETS], 'endpoint_signs':signs,
                           'minimum_endpoint_abs_det_lower_rounded_down':int(min(margins)*10**14)/10**14,
                           'pair_chord_lower_rounded_down':int(chord_lower(BRACKETS)*10**12)/10**12},
        'level':'Finite leading orthonormal-code symbol. Physical cell momentum, no interacting velocity estimate.'}
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
