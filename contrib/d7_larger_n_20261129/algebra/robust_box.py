"""Rational spectral guards and a literal-control box for the mass-two n=4 point."""
import argparse
from fractions import Fraction as F
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE/'audit'))
from certify import distances, n4_input
from physical import carrier_hopping, cmul, gaussian_det, matrix_at


def spectral_gap_lower(h):
    """Return a rational lower bound for min |eig(h)| for a Hermitian Gaussian matrix."""
    determinant, im = gaussian_det(h)
    assert im == 0 and determinant
    size = len(h)
    sums = []
    for row in range(size):
        total = F(0)
        for col in range(size):
            # Entry (row,col) of the adjugate deletes row col, column row.
            minor = [v[:row]+v[row+1:] for i, v in enumerate(h) if i != col]
            re, im = gaussian_det(minor)
            total += abs(re) + abs(im)
        sums.append(total)
    return (1 if determinant > 0 else -1), abs(determinant)/max(sums)


def guard_certificate():
    source = json.loads((BASE/'audit/input_n4_first.json').read_text())
    given = json.loads((BASE/'audit/certificate_n4_first.json').read_text())
    n, mass, m, _ = n4_input(source)
    t = carrier_hopping(n, mass)
    s = F(1, 1024)
    guards, disks = [], []
    for root in given['roots']:
        lo, hi = map(F, root['bracket'])
        centre = ((lo+hi)/2).limit_denominator(10**6)
        left = (centre-s)/(1+centre*s)
        right = (centre+s)/(1-centre*s)
        assert left < lo <= hi < right
        signs, lower_bounds = [], []
        for q in (left, right):
            sign, gap = spectral_gap_lower(matrix_at(t, m, q))
            signs.append(sign)
            lower_bounds.append(gap/(1+q*q))
        assert signs[0] * signs[1] == -1
        disks.append(((1-centre**2)/(1+centre**2), 2*centre/(1+centre**2), 2*s))
        guards.append(dict(q_centre=str(centre), q_ends=[str(left), str(right)], signs=signs,
                           abs_eigenvalue_lower=[str(x) for x in lower_bounds]))
    guard = min(F(x) for row in guards for x in row['abs_eigenvalue_lower'])
    assert guard > 0
    roots = distances(disks, list(range(len(disks))))
    pairs = list(combinations_with_replacement(range(len(disks)), 2))
    products = [(*cmul(disks[i][:2], disks[j][:2]), disks[i][2]+disks[j][2]) for i,j in pairs]
    sums = distances(products, pairs)
    assert min(F(roots['lower_bound']), F(sums['lower_bound'])) > 0
    # A simultaneously closed box uses at most half of the guard in norm.
    weak_width, mass_width = guard/20, guard/1536
    assert 5*weak_width+384*mass_width == guard/2
    assert mass-mass_width-F(1,4)>0 and (mass-mass_width-F(1,4))**2>3
    return dict(source='audit/input_n4_first.json', tangent_half_phase_shift=str(s),
                endpoints=guards, hermitian_endpoint_guard=str(guard), guard_decimal=float(guard),
                root_chord_lower=roots['lower_bound'], root_chord_decimal=roots['lower_decimal'],
                pair_product_chord_lower=sums['lower_bound'], pair_product_chord_decimal=sums['lower_decimal'],
                literal_weak_halfwidth=str(weak_width), literal_weak_halfwidth_decimal=float(weak_width),
                carrier_mass_halfwidth=str(mass_width), carrier_mass_halfwidth_decimal=float(mass_width))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-o', type=Path)
    args = parser.parse_args()
    output=json.dumps(guard_certificate(),indent=2)+'\n'
    if args.o:
        args.o.write_text(output)
    else:
        print(output,end='')
