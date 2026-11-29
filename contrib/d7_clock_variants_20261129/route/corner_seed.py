"""Exact leading-band certificate for one weak exchange across the frozen boundary.

The three inputs are the actual real coefficients of Q/2 and of the two
Hermitian quadratures of |R1 L0><R0 L1|. All polynomial and interval tests
use rational arithmetic. Floating-point numbers describe roots and speeds
only after the tests pass.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product as cartesian
from math import atan, cos, isqrt, sin
from pathlib import Path
import json
import sys


PRIOR = Path(__file__).resolve().parents[2] / "unbounded_smaller_d_20261128"
sys.path.insert(0, str(PRIOR / "compression_rules"))
from exact_seed7 import scalar_hopping  # noqa: E402


MU, KAPPA_RE, KAPPA_IM = F(1, 256), F(8, 256), F(1, 256)
VISIBILITY = F(9, 16)
T0 = scalar_hopping(n=2, mass=2)
(A, B), (C, D) = T0
BRACKETS = [(F(i, 1000), F(j, 1000)) for i, j in
            [(-970, -840), (-480, -394), (150, 310), (890, 990)]]


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(pair, coefficient):
    x, y = (coefficient * endpoint for endpoint in pair)
    return min(x, y), max(x, y)


def product(left, right):
    values = [a * b for a in left for b in right]
    return min(values), max(values)


def square(pair):
    a, b = pair
    return (F(0) if a <= 0 <= b else min(a*a, b*b)), max(a*a, b*b)


def determinant_interval(t, controls):
    """Interval for (1+t²)² det h(2 atan t), for fixed rational t."""
    x, y, u = 1 - t*t, 2*t, 1 + t*t
    mu, kr, ki = controls
    real_corner = add((C, C), scale(kr, VISIBILITY))
    imag_corner = scale(ki, VISIBILITY)
    first = add(scale(mu, u), (2*A*x, 2*A*x))
    second = add(scale(mu, u), (2*D*x, 2*D*x))
    off_real = add(add((B*x, B*x), scale(real_corner, x)), scale(imag_corner, -y))
    off_imag = add(add((B*y, B*y), scale(real_corner, -y)), scale(imag_corner, -x))
    return add(product(first, second), scale(add(square(off_real), square(off_imag)), -1))


def root_brackets(controls, brackets):
    signs = []
    for lo, hi in brackets:
        left, right = determinant_interval(lo, controls), determinant_interval(hi, controls)
        if left[0] > 0 and right[1] < 0:
            signs.append((left[0], -right[1]))
        else:
            assert left[1] < 0 and right[0] > 0, (lo, hi, left, right)
            signs.append((-left[1], right[0]))
    return min(min(pair) for pair in signs)


def known_sign(t, controls):
    low, high = determinant_interval(t, controls)
    if low > 0:
        return 1
    if high < 0:
        return -1
    return 0


def refine_box_bracket(controls, left, right, steps=12):
    """Keep only endpoints with a common determinant sign on the whole box."""
    left_sign, right_sign = known_sign(left, controls), known_sign(right, controls)
    assert left_sign * right_sign == -1
    ends = []
    for good, other, required in [(left, right, left_sign), (right, left, right_sign)]:
        for _ in range(steps):
            mid = (good + other)/2
            if known_sign(mid, controls) == required:
                good = mid
            else:
                other = mid
        ends.append(good)
    assert ends[0] < ends[1]
    return tuple(ends)


def box_certificate(params, radius, divisions):
    """Independent relative perturbations. Finite cover with closed boxes."""
    overall = [(p*(1-radius), p*(1+radius)) for p in params]
    coarse_margin = root_brackets(overall, BRACKETS)
    min_chord = F(2)
    for index in cartesian(range(divisions), repeat=3):
        controls = [(p*(1-radius+2*radius*i/divisions), p*(1-radius+2*radius*(i+1)/divisions))
                    for p, i in zip(params, index)]
        brackets = [refine_box_bracket(controls, lo, hi) for lo, hi in BRACKETS]
        min_chord = min(min_chord, pair_product_chord(brackets))
    assert min_chord > 0
    return dict(relative_radius=str(radius), subboxes=divisions**3,
                coarse_endpoint_polynomial_margin=float(coarse_margin),
                certified_pair_product_chord_lower=float(min_chord))


def sqrt_lower(value, bits=96):
    scale_value = 1 << bits
    return F(isqrt((value.numerator * scale_value**2) // value.denominator), scale_value)


def pair_product_chord(brackets):
    """Four product discs cover each comparison, including repeated indices."""
    z = []
    radius = []
    for a, b in brackets:
        t = (a+b)/2
        z.append(((1-t*t)/(1+t*t), 2*t/(1+t*t)))
        near_zero = F(0) if a <= 0 <= b else min(abs(a), abs(b))
        radius.append((b-a)/(1+near_zero**2))
    products = []
    for i, j in combinations_with_replacement(range(4), 2):
        x, y = z[i]
        u, v = z[j]
        products.append((x*u-y*v, x*v+y*u, radius[i]+radius[j]))
    return min(sqrt_lower((x-u)**2+(y-v)**2)-r-s
               for (x, y, r), (u, v, s) in combinations(products, 2))


def point_root(lo, hi, controls, iterations=75):
    def sign(t):
        a, b = determinant_interval(t, controls)
        assert a == b and a != 0
        return a > 0
    left_positive = sign(lo)
    for _ in range(iterations):
        mid = (lo+hi)/2
        if sign(mid) == left_positive:
            lo = mid
        else:
            hi = mid
    return lo, hi


def speed(k):
    """Physical Bloch slope at a simple zero, in units tau."""
    x, y = cos(k), sin(k)
    e = complex(float(C+VISIBILITY*KAPPA_RE), float(VISIBILITY*KAPPA_IM))
    z = complex(x, y)
    upper = float(B)*z + e.conjugate()*z.conjugate()
    derivative = 1j*(float(B)*z - e.conjugate()*z.conjugate())
    diag_0, diag_1 = (float(MU+2*v*x) for v in (A, D))
    det_derivative = -2*y*float(A)*diag_1 - 2*y*float(D)*diag_0
    det_derivative -= 2*(upper.conjugate()*derivative).real
    return det_derivative/(diag_0+diag_1)


def main():
    params = (MU, KAPPA_RE, KAPPA_IM)
    exact_controls = [(p, p) for p in params]
    boxes = [box_certificate(params, F(1, 50), 3), box_certificate(params, F(3, 100), 4)]
    tight = [point_root(lo, hi, exact_controls) for lo, hi in BRACKETS]
    angles = [2*atan(float((lo+hi)/2)) for lo, hi in tight]
    pair_margin = pair_product_chord(tight)
    sign_only = -B-C
    assert A*D > 0 and B != 0
    center_speed = 4*sqrt_lower(A*D*(A*D+B*B))/abs(A+D)
    payload = dict(
        mass=2, active_walk=1, vacuum_walk=1, n=2,
        T0=[[str(v) for v in row] for row in T0],
        direct_RL_visibility=str(VISIBILITY), weak_units="tau=lambda^2*g^2/16",
        physical_controls=[str(p) for p in params], control_order=["Q/2", "RL real", "RL imaginary"],
        tangent_half_angle_brackets=[[str(a), str(b)] for a, b in BRACKETS],
        robustness=boxes,
        point_certified_pair_product_chord_lower=float(pair_margin),
        point_angles=angles, point_slopes_in_tau=[speed(k) for k in angles],
        reciprocal_seed=dict(projected_RL_exact=str(sign_only),
                             physical_RL_over_tau=str(sign_only/VISIBILITY),
                             certified_speed_lower_in_tau=float(center_speed)),
        strong_parameter_audit="t_W=w=1, Delta=2-sqrt(2), g and lambda variable",
    )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
