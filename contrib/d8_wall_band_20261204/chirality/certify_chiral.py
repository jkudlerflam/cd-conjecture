"""Finite certificates for a physical imaginary exchange in the eight-state wall bond."""
import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb
from pathlib import Path
import sys

from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat, fmpq_poly
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from bond import LETTERS, full_bond
from check_finite import transfer
from check_selector import bounds as selector_bounds
sys.path.insert(0, str(HERE.parents[1] / "d7_seven_bit_retuning_20261203" / "certificate"))
from certify import (chart, determinant_polynomial, lower_decimal, matrix_at,
                     real_roots, real_value, sign)


def chiral_bond(w, D, g, lam, U, field, chi, termination=0, wall_mu=0):
    """Literal repeated 64-by-64 bond; field and chi are in lambda²g² units."""
    weak_scale = (lam*g)**2
    h = full_bond(w, D, g, lam, U, field=weak_scale*field, a=4, termination=termination,
                  wall_mu=wall_mu).astype(complex)
    pairs = list(product(LETTERS, repeat=2))
    a, b = pairs.index(("1", "0")), pairs.index(("0", "1"))
    h[a, b] += 1j*weak_scale*chi
    h[b, a] -= 1j*weak_scale*chi
    return h


def projected_field(n):
    """Check every code word and every microscopic swap touching it."""
    bits = list(product((0, 1), repeat=n))
    for state in bits:
        word = (0,) + state + (0,)
        assert sum(word) == sum(state)
        actual = {}
        for j, (x, y) in enumerate(zip(word, word[1:])):
            if x == y:
                continue
            swapped = word[:j] + (y, x) + word[j+2:]
            if swapped[0] == swapped[-1] == 0:
                actual[swapped[1:-1]] = y - x
        # Imaginary coefficient of c_i† c_(i+1) - c_(i+1)† c_i.
        # The Jordan-Wigner prefix signs at neighboring sites cancel.
        expected = {state[:i] + (y, x) + state[i+2:]: y - x
                    for i, (x, y) in enumerate(zip(state, state[1:])) if x != y}
        assert actual == expected
    return len(bits)


def sturm_small(t, eps):
    """Independent exact rational determinant and complete real-root count at n=3."""
    n = t.nrows()
    eye, skew = fmpq_mat(n, n), fmpq_mat(n, n)
    for i in range(n):
        eye[i, i] = 1
        if i + 1 < n:
            skew[i, i+1], skew[i+1, i] = 1, -1
    vals = []
    for q in range(2*n+1):
        re = (1-q*q)*(t + t.transpose()) + eps*(1+q*q)*eye
        im = 2*q*(t - t.transpose()) + eps*(1+q*q)*skew
        # det(re + y*im) is even in y, of degree at most three here.
        # Its value at y=i follows from its values at 0 and 1.
        vals.append(2*re.det() - (re + im).det())
    basis, p = fmpq_poly([1]), fmpq_poly([])
    for j in range(2*n + 1):
        p += vals[0]*basis
        vals = [b-a for a, b in zip(vals, vals[1:])]
        basis = basis*fmpq_poly([-j, 1])/(j+1)
    assert p.degree() == 2*n
    chain = [p, p.derivative()]
    while chain[-1].degree() > 0:
        rem = -(chain[-2] % chain[-1])
        assert rem
        primitive = rem.numer()
        chain.append(fmpq_poly(primitive // primitive.content()))
    def variations(direction):
        signs = [sign(poly[poly.degree()]) * direction**poly.degree() for poly in chain]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    return variations(-1) - variations(1)


def certify_case(n, exponent, expected, termination=0, extra_exchange_exponent=0):
    checked_words = projected_field(n)
    D = 4**(n+4) if termination else 4096
    t_exact = transfer(n, D, mass=4, walk=fmpq(1, 2), termination=termination)
    scale = abs(t_exact[0, 0])
    normalized = t_exact / scale
    eps = fmpq(1, 10**exponent)
    chi = eps / 10**extra_exchange_exponent
    small_check = sturm_small(normalized, eps) if n == 3 and eps == chi else None
    onsite = acb_mat(n, n)
    for i in range(n):
        onsite[i, i] = eps
        if i + 1 < n:
            onsite[i, i+1], onsite[i+1, i] = acb(0, arb(chi)), acb(0, -arb(chi))
    axis, phase, matrices, zero, infinity = chart(onsite, acb_mat(normalized))
    p = determinant_polynomial(matrices, zero, infinity)
    roots, cover = real_roots(p, 512)
    assert len(roots) == expected and (small_check is None or small_check == len(roots))
    derivative = p.derivative()
    phases, speeds, points = [], [], []
    for q in roots:
        cofactor = (-1)**(n-1)*real_value(matrix_at(matrices, q).charpoly()[1])
        assert sign(cofactor)
        velocity = derivative(q)/(2*cofactor)
        assert sign(velocity)
        speeds.append(velocity)
        phases.append(phase*acb(1 - q*q, 2*q)/(1 + q*q))
        points.append((phase.arg() + 2*q.atan()).str(15))
    pairs = [a*b for a, b in combinations_with_replacement(phases, 2)]
    chord = min(abs(a-b).lower() for a, b in combinations(pairs, 2))
    positive = sum(v > 0 for v in speeds)
    assert chord > 0 and 2*positive == expected
    result = {"n": n, "D": D, "left_termination": termination,
              "field_over_abs_T00": f"1e-{exponent}",
              "imaginary_exchange_over_abs_T00": f"1e-{exponent+extra_exchange_exponent}",
              "abs_T00": arb(scale).str(15), "code_words_checked": checked_words,
              "chart_axis_cayley_parameter": axis, "determinant_degree": p.degree(),
              "regular_projective_infinity": bool(sign(infinity)), "descartes_cover": cover,
              "simple_fermi_points": len(roots), "right_movers": positive,
              "unordered_pair_sums_with_doubles": len(pairs),
              "pair_sum_comparisons": comb(len(pairs), 2), "minimum_pair_chord_lower": lower_decimal(chord),
              "minimum_abs_cell_slope_in_abs_T00_units_lower": lower_decimal(min(abs(v).lower() for v in speeds)),
              "cell_momentum_intervals": points}
    if small_check is not None:
        result["exact_rational_sturm_count"] = small_check
    if termination:
        assert selector_bounds(n + 2, D, mass=4) > 0
        result["scalar_wall_selector_inequality_verified"] = True
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 2048
    # Integer amplitudes make this independent check of the new physical
    # local entries exact in binary floating point on the chosen example.
    h = chiral_bond(0.5, 4, 1, 1, 8, 1, 1)
    bare = full_bond(0.5, 4, 1, 1, 8, field=1, a=4)
    delta = h - bare
    assert np.array_equal(h, h.conj().T) and np.count_nonzero(delta) == 2
    pairs = list(product(LETTERS, repeat=2))
    assert delta[pairs.index(("1", "0")), pairs.index(("0", "1"))] == 1j
    cases = [(3, 9, 6), (10, 37, 12), (11, 41, 14), (10, 37, 12, 1), (11, 41, 18, 1)]
    data = {"a": 4, "w": "1/2", "working_precision_bits": ctx.prec,
            "examples": [certify_case(*case) for case in cases]}
    encoded = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
