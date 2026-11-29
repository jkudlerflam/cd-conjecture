"""Exclude ten unit-circle roots on specific entire real WR1 coefficient lines.

Hold the older six physical controls fixed. Evaluate the first two highest
harmonics of det[T z^2+M(zeta) z+T^T]/det(T) exactly over the cubic clock.
All ten roots on the circle would bound these coefficients by 10 and 45.
"""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from certify_wr1 import TEAM_A, carrier_hopping, controls, cubic_clock, file_hash, onsite_matrix
from certify import interpolate, interval_eval, quotient
from physical import inverse


def matrix_product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def e2(a):
    return sum(a[i][i] * a[j][j] - a[i][j] * a[j][i] for i, j in combinations(range(len(a)), 2))


def coefficients(theta, ti, tt, mu, eta, kl, kr):
    half = [(2 - theta) / 14, (4 - theta ** 2) / 14, (1 + theta + theta ** 2) / 14]
    w = half + half[::-1]
    m = onsite_matrix(w, mu, eta, kl, kr)
    a = matrix_product(ti, [[z[0] for z in row] for row in m])
    imag = matrix_product(ti, [[z[1] for z in row] for row in m])
    b = [[x * w[j] for j, x in enumerate(row)] for row in ti]
    ab = [[x + y for x, y in zip(row, other)] for row, other in zip(a, b)]
    return [trace(a), trace(b), trace(matrix_product(ti, tt)) + e2(a) - e2(imag),
            e2(ab) - e2(a) - e2(b), e2(b)]


def outward(box, denominator):
    a, b = box
    return [str(F((a * denominator) // 1, denominator)), str(-F((-b * denominator) // 1, denominator))]


def one_line(path):
    data = json.loads(path.read_text(), parse_float=str)
    mass, mu, eta, kl, kr, zeta = controls(data)
    assert zeta == 0
    t = carrier_hopping(5, mass)
    ti, tt = inverse(t), list(zip(*t))
    grid = list(map(F, range(5)))
    at = lambda theta: coefficients(theta, ti, tt, mu, eta, kl, kr)
    polys = [interpolate(grid, list(vals)) for vals in zip(*(at(x) for x in grid))]
    check = F(5, 3)
    assert all(interval_eval([(v, v) for v in p], (check, check)) == (val, val)
               for p, val in zip(polys, at(check)))
    _, theta_range, _ = cubic_clock(150)
    a, b, c0, c1, c2 = [interval_eval([(v, v) for v in p], theta_range) for p in polys]
    allowed = quotient((-10 - a[1], 10 - a[0]), b)
    # Widen to a short outward-rounded rational interval first. The test below
    # covers every zeta in the recorded interval, as well as every physical value.
    allowed = tuple(map(F, outward(allowed, 10 ** 12)))
    coefficient = interval_eval((c0, c1, c2), allowed)
    assert coefficient[0] > 45 or coefficient[1] < -45
    return {"source": str(path.relative_to(TEAM_A.parent)), "source_sha256": file_hash(path),
            "fixed_physical_controls": data, "trace_intercept_real_interval": outward(a, 10 ** 8),
            "trace_WR1_slope_interval": outward(b, 10 ** 8),
            "all_ten_unit_roots_require_zeta_in": list(map(str, allowed)),
            "zeta_interval_decimal": list(map(float, allowed)),
            "second_coefficient_real_interval_on_entire_recorded_zeta_window": outward(coefficient, 1),
            "max_allowed_second_coefficient_modulus_for_ten_unit_roots": 45,
            "ten_unit_roots_excluded_for_every_real_zeta": True}


def main():
    result = {"scope": "n=5 unbiased path. Only the WR1 coefficient varies independently over all reals on each specified line.",
              "unit": "tau=lambda^2 g^2 |v_0 v_5|^2",
              "sources_sha256": {p.name: file_hash(p) for p in (Path(__file__), Path(__file__).with_name("certify_wr1.py"),
                                                                 TEAM_A / "physical.py", TEAM_A / "certify.py", TEAM_A / "algebraic_n5.py")},
              "lines": [one_line(TEAM_A / name) for name in ("input_n5_eight.json", "input_n5_one_chiral.json",
                                                            "input_n5_partial.json")]}
    Path(__file__).with_name("zeta_slice.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps([[row["zeta_interval_decimal"], row["second_coefficient_real_interval_on_entire_recorded_zeta_window"]]
                      for row in result["lines"]]))


if __name__ == "__main__":
    main()
