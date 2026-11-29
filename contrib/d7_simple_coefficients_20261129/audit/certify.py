"""Independent exact physical-symbol certificates for n=2 and n=3.

Only Python's standard library is required. All root, velocity, pair,
endpoint-gap and perturbation decisions use rational inequalities.
Floating point finds initial sign-change candidates and displays results.
"""
import argparse
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations
import json
import math
from pathlib import Path

from literal_reduction import literal_reduction
from quadratic_field import Radical, approximate, bounds


def clock(n):
    if n == 2:
        return Radical(Q(0), Q(1), 2), [Q(1, 4), Q(1, 2), Q(1, 4)]
    if n == 4:
        return Radical(Q(0), Q(1), 3), [Q(1, 12), Q(1, 4), Q(1, 3), Q(1, 4), Q(1, 12)]
    assert n == 3
    edge = Radical(Q(1, 4), Q(-1, 20), 5)
    return Radical(Q(1, 2), Q(1, 2), 5), [edge, Q(1, 2)-edge, Q(1, 2)-edge, edge]


def physical_background(n, weights, fields, swaps):
    """Project actual one-bit physical words onto the normalized W clock."""
    matrix = [[(Q(0), Q(0)) for _ in range(n)] for _ in range(n)]
    profiles = [Q(0) for _ in range(n-1)]
    for j, weight in enumerate(weights):
        for bit in range(n):
            left = [('L', int(i == bit)) for i in range(j)]
            right = [('R', int(i == bit)) for i in range(j, n)]
            word = left + [('W', 0)] + right
            occupied = bit if bit < j else bit+1
            side = word[occupied][0]
            re, im = matrix[bit][bit]
            matrix[bit][bit] = re + weight*fields[side], im
            if occupied and word[occupied-1] == (side, 0):
                a, b = swaps[side]
                re, im = matrix[bit-1][bit]
                matrix[bit-1][bit] = re + weight*a, im + weight*b
                matrix[bit][bit-1] = re + weight*a, -(im + weight*b)
                profiles[bit-1] += weight
    return matrix, profiles


def cprod(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def det(matrix):
    re = im = Q(0)
    n = len(matrix)
    for cols in permutations(range(n)):
        parity = sum(cols[i] > cols[j] for i, j in combinations(range(n), 2))
        term = (Q((-1)**parity), Q(0))
        for i, j in enumerate(cols):
            term = cprod(term, matrix[i][j])
        re += term[0]
        im += term[1]
    return re, im


def minor(matrix, row, col):
    return [[v for j, v in enumerate(r) if j != col] for i, r in enumerate(matrix) if i != row]


def numerator(t, onsite, hopping):
    n = len(onsite)
    return [[((1+t*t)*onsite[i][j][0] + (1-t*t)*(hopping[i][j]+hopping[j][i]),
              (1+t*t)*onsite[i][j][1] + 2*t*(hopping[i][j]-hopping[j][i]))
             for j in range(n)] for i in range(n)]


def interpolate(values, start):
    """Newton forward interpolation on consecutive integer nodes."""
    result = [Q(0)] * len(values)
    basis = [Q(1)]
    for j in range(len(values)):
        for i, a in enumerate(basis):
            result[i] += a*values[0]
        v = -(start+j)
        basis = [(x+v*y)/(j+1) for x, y in zip([Q(0)]+basis, basis+[Q(0)])]
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def evaluate(coefs, t):
    value = 0
    for x in reversed(coefs):
        value = value*t + x
    return value


def strict_change(p, a, b):
    first, last = evaluate(p, a), evaluate(p, b)
    return first != 0 and last != 0 and (first > 0) != (last > 0)


def polynomial_data(onsite, hopping):
    n = len(onsite)
    vals, pmin = [], []
    for t in range(-n, n+1):
        m = numerator(Q(t), onsite, hopping)
        re, im = det(m)
        assert im == 0
        vals.append(re)
        pmin.append(sum(det(minor(m, j, j))[0] for j in range(n)))
    p, c = interpolate(vals, -n), interpolate(pmin, -n)
    assert p[-1] != 0 and c[-1] == c[-2] == 0
    for t in [Q(2, 7), Q(-5, 2)]:
        m = numerator(t, onsite, hopping)
        assert evaluate(p, t) == det(m)[0]
        assert evaluate(c, t) == sum(det(minor(m, j, j))[0] for j in range(n))
    return p, c[:-2]


def tight_root_boxes(poly):
    """Candidate brackets are hints; exact sign changes exhaust the degree."""
    scalar = [approximate(x) for x in poly]
    horizon = 2 + math.ceil(max(abs(x/scalar[-1]) for x in scalar[:-1]))
    boxes = []
    for size in (97, 503, 2011):
        mesh = {Q(i, size-abs(i)) for i in range(1-size, size)}
        mesh.update((Q(-horizon), Q(horizon)))
        samples = [(t, evaluate(scalar, float(t))) for t in sorted(mesh)]
        samples = [(x, v) for x, v in samples if v != 0]
        candidates = [(a, b) for (a, x), (b, y) in zip(samples, samples[1:]) if (x > 0) != (y > 0)]
        if len(candidates) == len(poly)-1:
            break
    assert len(candidates) == len(poly)-1, "leading band lacks the requested root certificate"
    for a, b in candidates:
        fa, fb = evaluate(poly, a), evaluate(poly, b)
        assert fa != 0 and fb != 0 and (fa > 0) != (fb > 0)
        while b-a > Q(1, 10**14):
            mid = (a+b)/2
            fm = evaluate(poly, mid)
            if fm == 0:
                a, b = mid-Q(1, 10**15), mid+Q(1, 10**15)
                break
            if (fa > 0) == (fm > 0):
                a = mid
            else:
                b = mid
        scale = 10**13
        lo, hi = Q(math.floor(a*scale)-1, scale), Q(math.ceil(b*scale)+1, scale)
        assert strict_change(poly, lo, hi)
        boxes.append((lo, hi))
    assert all(a[1] < b[0] for a, b in zip(boxes, boxes[1:]))
    return boxes


def sqrt_floor(x, bits=130):
    scale = 1 << bits
    return Q(math.isqrt((x.numerator*scale*scale)//x.denominator), scale)


def phase_discs(boxes):
    discs = []
    for a, b in boxes:
        t = (a+b)/2
        near = 0 if a*b <= 0 else min(abs(a), abs(b))
        discs.append((((1-t*t)/(1+t*t), 2*t/(1+t*t)), (b-a)/(1+near*near)))
    return discs


def separation(discs):
    return min(sqrt_floor((x[0]-y[0])**2 + (x[1]-y[1])**2)-rx-ry
               for (x, rx), (y, ry) in combinations(discs, 2))


def margins(boxes):
    discs = phase_discs(boxes)
    products = [(cprod(x, y), rx+ry) for (x, rx), (y, ry) in combinations_with_replacement(discs, 2)]
    return separation(discs), separation(products)


def interval_product(a, b):
    v = [x*y for x in a for y in b]
    return min(v), max(v)


def interval_evaluate(coefs, ts):
    lo = hi = Q(0)
    for c in reversed(coefs):
        a, b = interval_product((lo, hi), ts)
        x, y = bounds(c)
        lo, hi = a+x, b+y
    return lo, hi


def slopes(poly, principals, boxes):
    deriv = [i*a for i, a in enumerate(poly) if i]
    result = []
    for box in boxes:
        a, b = interval_evaluate(principals, box)
        assert a*b > 0
        lo, hi = interval_product(interval_evaluate(deriv, box), (1/(2*b), 1/(2*a)))
        assert lo*hi > 0
        result.append((lo, hi))
    return result


def endpoint_gap(onsite, hopping, t):
    """The smallest |eigenvalue| of H is at least 1/||H^-1||_F."""
    m = numerator(t, onsite, hopping)
    cofactor_norm2 = Q(0)
    for row in range(len(m)):
        for col in range(len(m)):
            re, im = det(minor(m, row, col))
            cofactor_norm2 += re*re + im*im
    determinant = det(m)[0]
    square = determinant**2 / (cofactor_norm2*(1+t*t)**2)
    return sqrt_floor(bounds(square)[0])


def nice_floor(x):
    """Round a positive rational down to two significant decimal digits."""
    assert x > 0
    k = 1-math.floor(math.log10(float(x)))
    unit = Q(10) ** (-k)
    return math.floor(x/unit)*unit


def certify(n, delta, fields, swaps, unit, box_mass=True):
    offset, weights = clock(n)
    tau = weights[0]**2
    assert unit in ('P', 'tau')
    factor = 1/tau if unit == 'P' else Q(1)
    fields = {s: v*factor for s, v in fields.items()}
    swaps = {s: (a*factor, b*factor) for s, (a,b) in swaps.items()}
    onsite, profiles = physical_background(n, weights, fields, swaps)
    hopping, vacuum_constant = literal_reduction(n, offset+delta)
    poly, principals = polynomial_data(onsite, hopping)
    boxes = tight_root_boxes(poly)
    root_gap, pair_gap = margins(boxes)
    assert root_gap > 0 and pair_gap > 0
    vel = slopes(poly, principals, boxes)
    mids = [(x+y)/2 for x, y in boxes]
    shift = nice_floor(min(pair_gap/12, root_gap/8, 1/(4*max(Q(1), *map(abs, mids)))))
    broad = [((t-shift)/(1+t*shift), (t+shift)/(1-t*shift)) for t in mids]
    assert all(a[1] < b[0] for a, b in zip(broad, broad[1:]))
    assert all(strict_change(poly, l, r) for l, r in broad)
    robust_root, robust_pair = margins(broad)
    assert min(robust_root, robust_pair) > 0
    gap = min(endpoint_gap(onsite, hopping, t) for row in broad for t in row)
    assert gap > 0
    adj_profiles = [Q(0), *profiles, Q(0)]
    rate = max(bounds(1+Q(1414214, 10**6)*(x+y))[1] for x, y in zip(adj_profiles, adj_profiles[1:]))
    fixed_weak = nice_floor(gap/rate)
    assert rate*fixed_weak < gap
    joint = None
    if box_mass:
        def mass_shift(step):
            endpoints = [literal_reduction(n, offset+delta+s*step)[0] for s in (-1, 1)]
            diff = [[max(bounds(hopping[i][j]-endpoints[0][i][j])[1],
                         bounds(endpoints[1][i][j]-hopping[i][j])[1])
                     for j in range(n)] for i in range(n)]
            assert all(endpoints[1][i][j] > hopping[i][j] and hopping[i][j] > endpoints[0][i][j]
                       for i in range(n) for j in range(n))
            return max(sum(diff[i][j]+diff[j][i] for j in range(n)) for i in range(n))

        joint_weak = nice_floor(gap/(2*rate))
        calibration = delta / 10**5
        mass_width = nice_floor(min(delta/10, calibration*gap/(2*mass_shift(calibration))))
        motion = mass_shift(mass_width)
        while rate*joint_weak + motion >= gap:
            mass_width /= 2
            motion = mass_shift(mass_width)
        joint = dict(delta_halfwidth=str(mass_width), weak_halfwidth_tau=str(joint_weak),
                     weak_halfwidth_P_lower=str(nice_floor(bounds(tau*joint_weak)[0])),
                     mass_symbol_norm_upper=float(motion),
                     joint_symbol_norm_upper=float(motion+rate*joint_weak))
    root_data = []
    for box, t, v in zip(boxes, mids, vel):
        scale = 10**13
        lower, upper = Q(math.floor(v[0]*scale), scale), Q(math.ceil(v[1]*scale), scale)
        root_data.append(dict(t_box=[str(x) for x in box], k=2*math.atan(float(t)),
                              slope_tau_interval=[str(lower), str(upper)],
                              slope_tau=float(sum(v)/2)))
    return dict(n=n, delta=str(delta), tau_over_P=approximate(tau), roots=root_data,
                pair_count=n*(2*n+1), root_chord_floor=str(nice_floor(root_gap)),
                pair_chord_floor=str(nice_floor(pair_gap)), tight_pair_chord_lower=float(pair_gap),
                minimum_abs_slope_tau_lower=float(min(min(abs(a), abs(b)) for a, b in vel)),
                independent_six_weak_radii=dict(fixed_delta_halfwidth_tau=str(fixed_weak),
                    fixed_delta_halfwidth_P_lower=str(nice_floor(bounds(tau*fixed_weak)[0])),
                    norm_cost_per_halfwidth=float(rate), endpoint_gap_lower_tau=float(gap),
                    broad_t_boxes=[[str(a),str(b)] for a,b in broad],
                    broad_pair_chord_lower=str(nice_floor(robust_pair))),
                joint_delta_and_six_weak_radii=joint,
                generated_combined_onsite_exact_zero=True,
                vacuum_constant_before_subtraction=approximate(vacuum_constant),
                hopping_tau=[[approximate(x) for x in row] for row in hopping])


def run(name, definition):
    n = definition['n']
    scale = Q(definition.get('scale', 1))
    fields = {s: scale*Q(x) for s, x in zip('LR', definition['fields'])}
    swaps = {s: tuple(scale*Q(x) for x in v) for s, v in zip('LR', definition['swaps'])}
    result = certify(n, Q(definition['delta']), fields, swaps, definition['unit'])
    return dict(seed=name, input=definition, **result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidates', type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = json.loads(args.candidates.read_text())
    out = [run(name, value) for name, value in data.items()]
    rendered = json.dumps(out, indent=2)+'\n'
    if args.output:
        args.output.write_text(rendered)
    else:
        print(rendered, end='')
