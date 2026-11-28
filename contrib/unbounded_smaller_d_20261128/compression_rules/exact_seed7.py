"""Exact two-flavour symbol for the seven-state background-control seed.

Python standard library only. This is finite leading-order band algebra,
not a proof of a microscopic CFT or of an arbitrary-flavour extension.
The path_3 carrier is different from the path_4 resonant seed at d=9.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import math
import time


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def inverse(a):
    n = len(a)
    b = [[F(a[i][j]) for j in range(n)] + [F(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):
        pivot = next(j for j in range(i, n) if b[j][i])
        b[i], b[pivot] = b[pivot], b[i]
        p = b[i][i]
        b[i] = [x / p for x in b[i]]
        for j in range(n):
            if j != i:
                p = b[j][i]
                if p:
                    b[j] = [x - p * y for x, y in zip(b[j], b[i])]
    return [row[n:] for row in b]


def determinant2(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def scalar_hopping(n=2, mass=2):
    s = n + 1
    h = [[mass * (i == j) - (abs(i - j) == 1) for j in range(s)] for i in range(s)]
    d = [[h[i // s][j // s] * (i % s == j % s)
          + (i // s == j // s) * h[i % s][j % s]
          for j in range(s * s)] for i in range(s * s)]
    r = inverse(d)
    assert matmul(d, r) == [[F(i == j) for j in range(s * s)] for i in range(s * s)]
    source = (s - 1) * s
    x = [row[source] for row in r]
    u = [[x[j] * (j // s == i) for i in range(n)] for j in range(s * s)]
    v = [[x[j] * (j % s == i) for i in range(n)] for j in range(s * s)]
    t = [[-2 * z for z in row] for row in matmul(matmul(transpose(u), r), v)]
    return t


def poly_value(coefficients, x):
    y = F(0)
    for coefficient in coefficients:
        y = y * x + coefficient
    return y


def complex_product(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def sqrt_lower(x, bits=80):
    """A rational lower bound for a positive square root, using integers."""
    scale = 1 << bits
    return F(math.isqrt((x.numerator * scale * scale) // x.denominator), scale)


def chiral_certificate(t, dett, center, radius, delta=F(1, 10000)):
    """Four roots and all pair sums separated, certified with rational boxes.

    With q=tan(k/2), the determinant times (1+q²)² is a rational quartic.
    Four disjoint sign-changing intervals certify four simple real roots.
    Exact rational points on the unit circle then certify all pair sums.
    """
    a = (t[0][1] - t[1][0]) / 2
    c = -4 * dett
    coefficients = [
        c * (radius**2 - (1 + center)**2) - delta**2,
        -8 * a * delta,
        2 * c * (radius**2 + 1 - center**2) - 2 * delta**2,
        -8 * a * delta,
        c * (radius**2 - (1 - center)**2) - delta**2,
    ]
    boxes = []
    for lo, hi in [(F(-2), F(-1)), (F(-1, 2), F(0)), (F(0), F(1, 2)), (F(1), F(2))]:
        flo, fhi = poly_value(coefficients, lo), poly_value(coefficients, hi)
        assert flo * fhi < 0
        for _ in range(64):
            mid = (lo + hi) / 2
            fmid = poly_value(coefficients, mid)
            assert fmid != 0
            if flo * fmid < 0:
                hi, fhi = mid, fmid
            else:
                lo, flo = mid, fmid
        boxes.append((lo, hi))
    # z(q)=(1-q²+2iq)/(1+q²) has |dz/dq|=2/(1+q²)<=2.
    # The radius below is therefore a certified chord bound around z(mid).
    zcenters, zradii = [], []
    for lo, hi in boxes:
        mid = (lo + hi) / 2
        zcenters.append(((1 - mid**2) / (1 + mid**2), 2 * mid / (1 + mid**2)))
        zradii.append(hi - lo)
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    products = [complex_product(zcenters[i], zcenters[j]) for i, j in pairs]
    radii = [zradii[i] + zradii[j] for i, j in pairs]
    minimum = F(2)
    closest = None
    for i in range(len(pairs)):
        for j in range(i):
            distance_squared = sum((products[i][k] - products[j][k])**2 for k in range(2))
            radius_sum = radii[i] + radii[j]
            assert distance_squared > radius_sum**2
            lower = sqrt_lower(distance_squared) - radius_sum
            if lower < minimum:
                minimum, closest = lower, (pairs[j], pairs[i])
    return dict(
        delta=str(delta), quartic_descending=[str(x) for x in coefficients],
        tan_half_angle_boxes=[[str(lo), str(hi)] for lo, hi in boxes],
        root_angles_decimal=[2 * math.atan(float((lo + hi) / 2)) for lo, hi in boxes],
        four_simple_real_roots_exact=True, all_10_pair_sums_distinct_exact=True,
        minimum_pair_chord_lower_bound=str(minimum),
        minimum_pair_chord_lower_bound_decimal=float(minimum), closest_pairs=closest,
        pair_center_difference_derivative_at_zero=str(8 * a / (c * radius)),
    )


def robustness_certificate(t, s, dets, x0, eps2, chiral, halfwidth=F(1, 1000000)):
    """Certify an independent four-real-control box around the n=2 point.

    Controls are (mu, eta, Re kappa, Im kappa), with weak_scale removed.
    Each may change by at most halfwidth. The scalar hopping T is held fixed.
    This is a band-only box, not a finite-g/lambda or CFT certificate.
    """
    tr = s[0][0] + s[1][1]
    disc = tr * tr - 4 * dets
    scale_lo = sqrt_lower(eps2 / disc)
    scale_hi = scale_lo + F(1, 1 << 80)
    mupper = []
    for i in range(2):
        row = []
        for j in range(2):
            b = tr * s[i][j] - 2 * dets * (i == j)
            assert b > 0
            row.append(scale_hi * b - 2 * x0 * s[i][j])
        mupper.append(row)
    delta = F(chiral['delta'])
    # Uniform row-sum bound for every k in the orthonormal code metric.
    norm_bound = F(2, 25)
    for i in range(2):
        j = 1 - i
        assert mupper[i][i] + 2 * abs(t[i][i]) + mupper[i][j] + abs(delta) + abs(t[i][j]) + abs(t[j][i]) < norm_bound
    # |E_00|<=7e/4, |E_11|<=5e/4, |E_01|<=e/sqrt(2), hence ||E||<3e.
    perturbation_norm = 3 * halfwidth
    determinant_error = 2 * norm_bound * perturbation_norm + perturbation_norm**2
    coefficients = list(map(F, chiral['quartic_descending']))
    products, product_radii, boxes = [], [], []
    zcenters, zradii = [], []
    endpoint_minimum = F(1)
    for endpoints in chiral['tan_half_angle_boxes']:
        lo, hi = map(F, endpoints)
        mid = (lo + hi) / 2
        rad = (1 + mid**2) / 64
        lo, hi = mid - rad, mid + rad
        values = [poly_value(coefficients, q) / (1 + q*q)**2 for q in (lo, hi)]
        assert values[0] * values[1] < 0
        for value in values:
            assert abs(value) > determinant_error
            endpoint_minimum = min(endpoint_minimum, abs(value))
        boxes.append((lo, hi))
        assert lo * hi > 0
        minabs = min(abs(lo), abs(hi))
        zradii.append(2 * rad / (1 + minabs**2))
        zcenters.append(((1 - mid**2) / (1 + mid**2), 2 * mid / (1 + mid**2)))
    assert all(boxes[i][1] < boxes[i+1][0] for i in range(3))
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    products = [complex_product(zcenters[i], zcenters[j]) for i, j in pairs]
    product_radii = [zradii[i] + zradii[j] for i, j in pairs]
    chord_lower = F(2)
    for i in range(len(pairs)):
        for j in range(i):
            distance_squared = sum((products[i][k] - products[j][k])**2 for k in range(2))
            lower = sqrt_lower(distance_squared) - product_radii[i] - product_radii[j]
            assert lower > 0
            chord_lower = min(chord_lower, lower)
    # Four sign-changing intervals for a real quartic give four simple roots.
    # The Hermitian trace is nonzero at each root because the central lower
    # trace bound is > .016, while |tr E| <= 3e.
    central_trace_lower = (scale_lo * disc - 2 * x0 * tr) - 2 * abs(tr)
    assert central_trace_lower > F(1, 100) + 3 * halfwidth
    return dict(
        controls=['mu', 'eta', 'Re kappa', 'Im kappa'],
        independent_absolute_halfwidth=str(halfwidth),
        fixed_hopping='The exact mass-2 path_3 T; higher perturbative orders are excluded.',
        all_four_roots_simple_and_all_pair_sums_distinct=True,
        central_endpoint_determinant_minimum_decimal=float(endpoint_minimum),
        worst_case_determinant_perturbation=str(determinant_error),
        minimum_pair_chord_lower_bound_decimal=float(chord_lower),
    )


def main():
    started = time.monotonic()
    t = scalar_hopping()
    s = [[(t[i][j] + t[j][i]) / 2 for j in range(2)] for i in range(2)]
    a = [[(t[i][j] - t[j][i]) / 2 for j in range(2)] for i in range(2)]
    dets, dett = determinant2(s), determinant2(t)
    rho2 = a[0][1] ** 2 / (-dets)
    assert dets < 0 and dett < 0 and 0 < rho2 < 1
    center, radius = F(1, 5), F(2, 3)
    x0 = (1 - rho2) * center
    eps2 = 4 * (rho2 + (1 - rho2) * (radius**2 - rho2 * center**2))
    tr = s[0][0] + s[1][1]
    disc = tr * tr - 4 * dets
    assert tr < 0 and x0 > 0
    # A sufficient strict trace bound makes the other eigenvalue positive.
    assert eps2 * disc > 4 * tr * tr
    for root in (center - radius, center + radius):
        assert eps2 - 4 * ((root - x0) ** 2 + rho2 * (1 - root**2)) == 0
    # M is defined algebraically; these floats are diagnostics only.
    abs_s = [[float(tr * s[i][j] - 2 * dets * (i == j)) / math.sqrt(float(disc))
              for j in range(2)] for i in range(2)]
    m = [[math.sqrt(float(eps2)) * abs_s[i][j] - 2 * float(x0 * s[i][j])
          for j in range(2)] for i in range(2)]
    eta = 2 * (m[0][0] - m[1][1])
    mu = m[0][0] - 3 * eta / 4
    kappa = 2 * m[0][1]
    chiral = chiral_certificate(t, dett, center, radius)
    robust = robustness_certificate(t, s, dets, x0, eps2, chiral)
    out = dict(
        physical_dimension=7, payload_flavours=2, clock_vertices=3, mass=2,
        port="+|B,A><W,W|-|A,B><W,W| + Hermitian conjugate",
        T=[[str(x) for x in row] for row in t], detS=str(dets), detT=str(dett),
        rho_squared=str(rho2), x0=str(x0), epsilon_squared=str(eps2),
        cos_roots=[str(center - radius), str(center + radius)],
        identity="det h(k)=4*(-detS)*(1-rho_squared)*(radius^2-(cos(k)-center)^2)",
        exact_inverse_and_root_checks=True,
        M_decimal=m, physical_controls_decimal=dict(mu=mu, eta=eta, kappa=kappa),
        projected_profiles=dict(left=["3/4", "1/4"], matched_swap="1/2"),
        chiral_certificate=chiral,
        independent_control_box=robust,
        elapsed_seconds=time.monotonic() - started,
        scope="Leading quadratic coefficient only; no arbitrary-n or microscopic CFT theorem.",
    )
    path = Path(__file__).with_name("exact_seed7.json")
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
