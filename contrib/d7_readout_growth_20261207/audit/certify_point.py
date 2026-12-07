"""Enclose all roots and orthonormal velocities for a physical WR1 point.

Uses the literal algebraic clock weights. The carrier is a verified
linear solve of the physical square grid. Requires python-flint 0.9.
"""
import argparse
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path
import sys

import flint
from flint import acb, acb_mat, arb, ctx

from harmonic_box import CONTRIB, HERE, PRIOR, clock_generators, scalar
from physical_wr1 import literal_fock_check
from certify import (chart, determinant_polynomial, hopping, lower_decimal,
                     matrix_at, real_roots, real_value, sign)
from harmonic_test import laurent


def upper_decimal(x):
    from decimal import Decimal
    mid, rad, exp = map(int, x.mid_rad_10exp(18))
    return str(Decimal(f"{mid+rad}e{exp}").normalize())


def matrices(data):
    n = data["n"]
    gens = clock_generators(n)
    # The last two real generators have the explicit prefactor i removed.
    contacts = [scalar(data["mu"]), scalar(data["eta"]), scalar(data["kappaL"][0]),
                scalar(data["kappaR"][0]), scalar(data.get("zeta", "0")),
                acb(0, scalar(data["kappaL"][1])), acb(0, scalar(data["kappaR"][1]))]
    m = acb_mat(n, n)
    for a, g in zip(contacts, gens):
        m += a*acb_mat(g)
    mass = scalar(data["mass"])
    if not mass > 2*(arb.pi()/(n+2)).cos():
        raise ValueError("Carrier mass must exceed the vacuum path radius.")
    return m, acb_mat(hopping(n, mass))


def check(path, bits=768, root_bits=144):
    ctx.prec = bits
    data = json.loads(path.read_text())
    n = data["n"]
    m, t = matrices(data)
    determinant = t.det()
    assert abs(determinant) > 0
    axis, phase, pencil, zero, infinity = chart(m, t)
    poly = determinant_polynomial(pencil, zero, infinity)
    roots, cover = real_roots(poly, root_bits)
    derivative = poly.derivative()
    rows, phases, speeds = [], [], []
    for q in roots:
        characteristic = matrix_at(pencil, q).charpoly()
        coef = real_value(characteristic[1])*(-1)**(n-1)
        assert sign(coef)
        velocity = derivative(q)/(2*coef)
        assert sign(velocity)
        z = phase*acb(1-q*q, 2*q)/(1+q*q)
        phases.append(z)
        speeds.append(abs(velocity))
        # Remove the exact energy-zero factor. Descartes for the remaining
        # real eigenvalues is exact when the two variation sums exhaust n-1.
        coeffs = [real_value(characteristic[j]) for j in range(1, n+1)]
        signs = [sign(c) for c in coeffs]
        observed = None
        if all(signs):
            pos = sum(x != y for x, y in zip(signs, signs[1:]))
            neg = sum(x == y for x, y in zip(signs, signs[1:]))
            assert neg+pos == n-1
            observed = {"positive": pos, "negative": neg, "zero": 1}
        rows.append({"cayley_coordinate": q.str(25), "cell_momentum": z.arg().str(25),
                     "cell_velocity": velocity.str(25), "band_inertia": observed})
    counts = [sum(sign(speed) == sense for speed in
                  (derivative(q)/(2*(-1)**(n-1)*real_value(matrix_at(pencil, q).charpoly()[1]))
                   for q in roots)) for sense in (-1, 1)]
    assert counts[0] == counts[1]
    products = [phases[i]*phases[j] for i, j in combinations_with_replacement(range(len(roots)), 2)]
    pair_bounds = [abs(a-b).lower() for a, b in combinations(products, 2)]
    root_bounds = [abs(a-b).lower() for a, b in combinations(phases, 2)]
    reciprocal = all(scalar(data[k][1]).is_zero() for k in ("kappaL", "kappaR"))
    if reciprocal and len(roots) >= 6:
        assert any(not x > 0 for x in pair_bounds)
    fs = [abs(laurent(poly, j)) for j in range(n+1)]
    fs[0] = fs[0].intersection(abs(determinant))
    assert fs[0] > 0
    amplitude = (sum(fs[1:-1])+fs[-1]/2)/fs[0]
    derivative_sum = sum((n-j)*fs[j] for j in range(1, n))/(n*fs[0])
    files = [Path(__file__).resolve(), HERE/"physical_wr1.py", HERE/"harmonic_box.py",
             PRIOR/"certify.py", PRIOR/"harmonic_test.py", path]
    return {"physical_controls": data,
            "scope": "Orthonormal full-Fock leading band. Cell energy in lambda^2 g^2 w0^2 units.",
            "working_bits": bits, "root_bracket_bits": root_bits, "python_flint_version": flint.__version__,
            "source_sha256": {str(f.relative_to(CONTRIB)): sha256(f.read_bytes()).hexdigest() for f in files},
            "clock_words_verified": literal_fock_check(n)["physical_clock_words_checked"],
            "det_T": determinant.real.str(20), "cayley_axis": axis, "degree": poly.degree(),
            "descartes_coverage": cover, "fermi_points": len(roots), "left_movers": counts[0],
            "right_movers": counts[1], "reciprocal": reciprocal,
            "minimum_abs_cell_slope_above": lower_decimal(min(s.lower() for s in speeds)) if speeds else None,
            "minimum_root_chord_above": lower_decimal(min(root_bounds)) if root_bounds else None,
            "unordered_products": len(products), "pair_comparisons": comb(len(products), 2),
            "unresolved_pair_comparisons": sum(not s > 0 for s in pair_bounds),
            "minimum_pair_chord_lower_bound": lower_decimal(min(pair_bounds)) if pair_bounds else None,
            "harmonic_amplitude_remainder_over_2abs_Fn_upper": upper_decimal(amplitude),
            "harmonic_derivative_remainder_over_2nabs_Fn_upper": upper_decimal(derivative_sum),
            "points_in_cayley_order": rows}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("-o", "--output", type=Path)
    p.add_argument("--bits", type=int, default=768)
    p.add_argument("--root-bits", type=int, default=144)
    args = p.parse_args()
    result = check(args.input.resolve(), args.bits, args.root_bits)
    out = json.dumps(result, indent=2)+"\n"
    if args.output:
        args.output.write_text(out)
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
