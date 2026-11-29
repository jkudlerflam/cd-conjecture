"""Independent rational verification of the manager's joint n=4 mass/control box."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from certify import n4_input
from physical import carrier_hopping, clock_controls, cmul, inverse, rational_n4_clock


def z(q):
    return (1-q*q)/(1+q*q), 2*q/(1+q*q)


def complex_realification(t, m, q):
    cosine, sine = z(q)
    s = len(t)
    re = [[m[i][j][0]+cosine*(t[i][j]+t[j][i]) for j in range(s)] for i in range(s)]
    im = [[m[i][j][1]+sine*(t[i][j]-t[j][i]) for j in range(s)] for i in range(s)]
    mat = [a+[-v for v in b] for a, b in zip(re, im)]+[b+a for a, b in zip(re, im)]
    assert all(mat[i][j] == mat[j][i] for i in range(2*s) for j in range(2*s))
    return mat


def negative_inertia(matrix):
    block = matrix
    negative = 0
    while block:
        pivot = block[0][0]
        assert pivot
        negative += int(pivot < 0)
        block = [[row[j+1]-row[0]*block[0][j+1]/pivot for j in range(len(block)-1)]
                 for row in block[1:]]
    return negative


def rational_min_chord_check(points, radius, claimed):
    return all((a[0]-b[0])**2+(a[1]-b[1])**2 >= (2*radius+claimed)**2
               for a, b in combinations(points, 2))


def monotone_carrier_box(guard):
    # T'_ij >= 0 and T''_ij <= 0 throughout the positive-gap domain.
    # A secant to the left bounds each derivative on the candidate interval.
    a, b = F('1.998'), F('1.999')
    t1, t2 = carrier_hopping(4, a), carrier_hopping(4, b)
    secant = [[(v-u)/(b-a) for u, v in zip(s1, s2)] for s1, s2 in zip(t1, t2)]
    assert all(v > 0 for row in secant for v in row)
    carrier = max(sum(secant[i][j]+secant[j][i] for j in range(4)) for i in range(4))
    p, ll, rr = clock_controls(rational_n4_clock())
    both = [F(0)] + [x+y for x, y in zip(ll, rr)] + [F(0)]
    # Componentwise complex exchange perturbations of size e have norm
    # <=sqrt(2)e<1.5e. Use the actual profile at the same Hermitian row.
    weak = max(1+v+F(3, 2)*(both[i]+both[i+1]) for i, v in enumerate(p))
    eps, dm = F(1, 10**14), F(1, 10**13)
    assert 2-dm >= b > a and a*a > 3
    assert weak < 4 and carrier < F(514, 1000)
    spent = weak*eps+carrier*dm
    assert spent < guard
    return dict(secant_masses=[str(a), str(b)], endpoint_mass_lipschitz_upper=str(carrier),
                mass_lipschitz_decimal=float(carrier), weak_lipschitz_upper=str(weak),
                independent_weak_halfwidth=str(eps), independent_mass_halfwidth=str(dm),
                total_error_upper=str(spent), total_error_decimal=float(spent),
                remaining_guard_decimal=float(guard-spent))


def check():
    here = Path(__file__).resolve().parent
    data = json.loads((here/'input_n4_first.json').read_text())
    reference = json.loads((here.parent/'algebra/robust_box.json').read_text())
    n, mass, m, _ = n4_input(data)
    t = carrier_hopping(n, mass)
    current = json.loads((here/'certificate_n4_first.json').read_text())
    shift = F(reference['tangent_half_phase_shift'])
    centres, guards = [], []
    for i, (row, root) in enumerate(zip(reference['endpoints'], current['roots'], strict=True)):
        centre = F(row['q_centre'])
        ends = list(map(F, row['q_ends']))
        assert ends == [(centre-shift)/(1+centre*shift), (centre+shift)/(1-centre*shift)]
        assert 1 > abs(centre*shift) and ends[0] < F(root['bracket'][0]) <= F(root['bracket'][1]) < ends[1]
        centres.append(z(centre))
        for side, q in enumerate(ends):
            chord2 = sum((a-b)**2 for a, b in zip(z(q), z(centre)))
            assert chord2 == 4*shift**2/(1+shift**2) < 4*shift**2
            mat = complex_realification(t, m, q)
            inv = inverse(mat)
            # This real symmetric matrix doubles the Hermitian spectrum; its
            # infinity norm equals the largest sum of |Re|+|Im| in h^-1.
            guard = 1/max(sum(abs(x) for x in r) for r in inv)
            neg = negative_inertia(mat)
            assert neg % 2 == 0 and (-1)**(neg//2) == row['signs'][side]
            assert guard == F(row['abs_eigenvalue_lower'][side])
            guards.append((guard, i, side))
    floor, i, side = min(guards)
    assert floor == F(reference['hermitian_endpoint_guard'])
    pairs = [cmul(centres[i], centres[j]) for i, j in combinations_with_replacement(range(n*2), 2)]
    assert rational_min_chord_check(centres, 2*shift, F(reference['root_chord_lower']))
    assert rational_min_chord_check(pairs, 4*shift, F(reference['pair_product_chord_lower']))
    weak, dm = F(reference['literal_weak_halfwidth']), F(reference['carrier_mass_halfwidth'])
    assert 5*weak+384*dm == floor/2
    # Delta > 1/4 throughout; hence ||R||<2 and ||R'||<8.
    assert mass-dm > F(1, 4) and (mass-dm-F(1, 4))**2 > 3
    return dict(all_16_signed_spectral_guards_exactly_equal=True, worst_index_zero_based=i,
                worst_side=['left', 'right'][side], worst_guard=str(floor), worst_guard_decimal=float(floor),
                root_chords_greater_than='0.553369', pair_chords_greater_than='0.0113003',
                six_control_bound_per_halfwidth=5, mass_bound_per_halfwidth=384,
                total_perturbation_fraction_of_guard='1/2',
                sharper_joint_box=monotone_carrier_box(floor))


if __name__ == '__main__':
    path = Path(__file__).with_suffix('.json')
    path.write_text(json.dumps(check(), indent=2)+'\n')
