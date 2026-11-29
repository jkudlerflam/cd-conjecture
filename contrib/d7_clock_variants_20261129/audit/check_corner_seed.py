"""Independent exact n=2 direct-boundary-exchange and n=4 tuned-rung checks.

Reconstruct the path-pair matrix, evaluate the determinant from permutations
over Gaussian rationals, and isolate real projective roots with Sturm counts.
Physical slopes also use directly diagonalized orthonormal Bloch matrices.
"""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import atan, isqrt
import json
from pathlib import Path

import numpy as np

from check_clock_variants import rational_inverse


def cmul(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def scalar_hopping(n, w, lr=F(0), li=F(0)):
    # a=2, p=-1, q=1, r=1, ell=lr+i li. Projectors include inactive n.
    pair = list(product(range(n + 1), repeat=2))
    clock = [[F(4 * (a == b)) - w * (sum(abs(u - v) for u, v in zip(a, b)) == 1)
              for b in pair] for a in pair]
    inverse = rational_inverse(clock)
    source = pair.index((n, 0))
    x = [row[source] for row in inverse]
    bare = [[2 * sum(x[k] * inverse[k][m] * x[m]
                     for k, a in enumerate(pair) if a[0] == i
                     for m, b in enumerate(pair) if b[1] == j)
             for j in range(n + 1)] for i in range(n + 1)]
    return [[(-bare[i][j] + lr * (bare[i + 1][j] + bare[i][j + 1])
              - (lr ** 2 + li ** 2) * bare[i + 1][j + 1],
              li * (bare[i][j + 1] - bare[i + 1][j])) for j in range(n)] for i in range(n)]


def scaled_determinant(t, matrix, mu):
    n = len(matrix)
    x, y, norm = 1 - t ** 2, 2 * t, 1 + t ** 2
    h = [[(mu * norm * (i == j) + x * (matrix[i][j][0] + matrix[j][i][0])
           - y * (matrix[i][j][1] + matrix[j][i][1]),
           x * (matrix[i][j][1] - matrix[j][i][1]) + y * (matrix[i][j][0] - matrix[j][i][0]))
          for j in range(n)] for i in range(n)]
    re, im = F(0), F(0)
    for perm in permutations(range(n)):
        parity = sum(perm[i] > perm[j] for i, j in combinations(range(n), 2))
        z = ((-1) ** parity, 0)
        for i, j in enumerate(perm):
            z = cmul(z, h[i][j])
        re += z[0]
        im += z[1]
    assert im == 0
    return re


def value(poly, t):
    y = F(0)
    for c in reversed(poly):
        y = y * t + c
    return y


def determinant_polynomial(matrix, mu):
    # The projective determinant is a real polynomial of degree <=2n.
    n = len(matrix)
    points = [F(j) for j in range(-n, n + 1)]
    coeff = [F(0)] * len(points)
    for t in points:
        basis = [F(1)]
        for u in points:
            if u != t:
                base = [F(0)] * (len(basis) + 1)
                for j, c in enumerate(basis):
                    base[j] -= u * c / (t - u)
                    base[j + 1] += c / (t - u)
                basis = base
        y = scaled_determinant(t, matrix, mu)
        coeff = [c + y * b for c, b in zip(coeff, basis)]
    for t in (F(-9, 7), F(7, 12), F(13, 8)):
        assert value(coeff, t) == scaled_determinant(t, matrix, mu)
    assert coeff[-1]  # no point at k=pi
    return coeff


def divide_remainder(poly, divisor):
    remainder = list(poly)
    while len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        leading = remainder[-1] / divisor[-1]
        for j, c in enumerate(divisor):
            remainder[shift + j] -= leading * c
        while remainder and remainder[-1] == 0:
            remainder.pop()
    return remainder


def all_roots(coeff):
    derivative = [i * coeff[i] for i in range(1, len(coeff))]
    chain = [coeff, derivative]
    while True:
        rem = divide_remainder(chain[-2], chain[-1])
        if not rem:
            break
        chain.append([-c for c in rem])
    assert len(chain[-1]) == 1  # all projective roots are simple
    def var(side):
        signs = [side ** (len(p) - 1) * (1 if p[-1] > 0 else -1) for p in chain]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    count = var(-1) - var(1)
    grid = [F(j, 16) for j in range(-128, 129)]
    assert all(value(coeff, x) for x in grid)
    boxes = [[a, b] for a, b in zip(grid, grid[1:]) if value(coeff, a) * value(coeff, b) < 0]
    assert len(boxes) == count
    for box in boxes:
        for _ in range(55):
            lo, hi = box
            mid = (lo + hi) / 2
            fm = value(coeff, mid)
            assert fm
            box[1 if fm * value(coeff, lo) < 0 else 0] = mid
    return boxes, [var(-1), var(1)]


def sqrt_lower(x):
    den = 10 ** 15
    return F(isqrt(x.numerator * den ** 2 // x.denominator), den)


def pair_bound(boxes):
    # Rational chord discs around e^(2 i atan(mid)) bound all endpoints.
    roots, error = [], []
    for lo, hi in boxes:
        mid = (lo + hi) / 2
        roots.append(((1 - mid ** 2) / (1 + mid ** 2), 2 * mid / (1 + mid ** 2)))
        error.append(hi - lo)
    pairs = list(combinations_with_replacement(range(len(boxes)), 2))
    centers = [cmul(roots[i], roots[j]) for i, j in pairs]
    radii = [error[i] + error[j] for i, j in pairs]
    return min(sqrt_lower(sum((a - b) ** 2 for a, b in zip(centers[i], centers[j]))) - radii[i] - radii[j]
               for i, j in combinations(range(len(pairs)), 2))


def physical_slopes(matrix, mu, boxes):
    t = np.array([[complex(float(x), float(y)) for x, y in row] for row in matrix])
    roots, slopes, errors = [], [], []
    for lo, hi in boxes:
        k = 2 * atan(float((lo + hi) / 2))
        z = np.exp(1j * k)
        h = float(mu) * np.eye(len(t)) + z * t + np.conj(z) * t.conj().T
        e, modes = np.linalg.eigh(h)
        j = np.argmin(abs(e))
        u = modes[:, j]
        dv = np.vdot(u, (1j * z * t - 1j * np.conj(z) * t.conj().T) @ u).real
        roots.append(k)
        slopes.append(float(dv))
        errors.append(float(abs(e[j])))
    return {"unit_cell_angles": roots, "orthonormal_unit_cell_slopes": slopes,
            "null_eigenvalue_residual": max(errors)}


def family_box(matrix, mu, boxes, coeff):
    # One conservative independent absolute box. All endpoint and determinant
    # bounds use rationals; stronger subdivided relative boxes are a separate test.
    radius = F(1, 128)
    wider = [[(a + b) / 2 - radius, (a + b) / 2 + radius] for a, b in boxes]
    assert all(value(coeff, a) * value(coeff, b) < 0 for a, b in wider)
    chord = pair_bound(wider)
    assert chord > F(1, 8)
    margin = min(abs(value(coeff, t)) / (1 + t ** 2) ** 2 for bracket in wider for t in bracket)
    # A conservative max-row upper norm for Hermitian h(k).
    norm = max(abs(mu) + sum(sum(map(abs, matrix[i][j])) + sum(map(abs, matrix[j][i]))
                              for j in range(2)) for i in range(2))
    for power in range(12, 50):
        eps = F(1, 2 ** power)
        change = 2 * eps  # |dmu|+9/16*sqrt(2)*eps <2 eps
        if 2 * norm * change + change ** 2 < margin:
            break
    else:
        raise RuntimeError("No sufficient perturbation budget in tested range")
    return {"controls": ["mu", "Re kappa", "Im kappa"], "absolute_halfwidth": str(eps),
            "rational_endpoint_det_margin": str(margin), "pair_chord_floor": str(chord),
            "pair_chord_floor_decimal": float(chord)}


def main():
    t = scalar_hopping(2, F(1))
    assert t == [[(F(-4071, 1404928), 0), (F(-1367, 702464), 0)],
                 [(F(-12343, 702464), 0), (F(-9, 1024), 0)]]
    factor, mu, kr, ki = F(9, 16), F(1, 256), F(8, 256), F(1, 256)
    t[1][0] = (t[1][0][0] + factor * kr, factor * ki)
    p = determinant_polynomial(t, mu)
    boxes, var = all_roots(p)
    assert len(boxes) == 4 and pair_bound(boxes) > F(23, 100)
    dyadic = {"model": "n=2, a=2, w=t_W=1, p=-1, q=1, r=1, ell=0; direct RL corner",
               "physical_weak_scale": "tau=lambda^2 g^2/16 (code cell momentum)",
               "mu": str(mu), "kappa": [str(kr), str(ki)], "edge_projection": str(factor),
               "coefficients_low_to_high": [str(y) for y in p], "sturm_variations": var,
               "rational_root_brackets": [[str(a), str(b)] for a, b in boxes],
               "all_ten_pair_products_distinct": True, "pair_chord_lower_bound_decimal": float(pair_bound(boxes)),
               "pair_chord_lower_bound": str(pair_bound(boxes)),
               "robustness": family_box(t, mu, boxes, p), **physical_slopes(t, mu, boxes)}

    s4 = scalar_hopping(4, F(1, 4), F(19, 2560), F(1, 256))
    p4 = determinant_polynomial(s4, F(0))
    boxes4, v4 = all_roots(p4)
    assert len(boxes4) == 4
    fixed = {"model": "n=4,a=2,w=1/4,p=-1,q=1,r=1,ell=(19/10+i)/256, zero background",
             "coefficients_low_to_high": [str(y) for y in p4], "sturm_variations": v4,
             "rational_root_brackets": [[str(a), str(b)] for a, b in boxes4],
             "square_free": True, "pair_product_collisions_from_antipodes": True,
             **physical_slopes(s4, F(0), boxes4)}
    data = {"dyadic_corner_field": dyadic, "near_singular_four_bit_rungs": fixed}
    Path(__file__).with_name("corner_seed_checks.json").write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps({"n2_chord_bound": dyadic["pair_chord_lower_bound_decimal"],
                      "n2_absolute_weak_control_halfwidth": dyadic["robustness"]["absolute_halfwidth"],
                      "n4_real_root_count": len(boxes4)}))


if __name__ == "__main__":
    main()
