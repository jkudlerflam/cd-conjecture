"""Certify Fermi momenta of the finite seven-state trimer with one current."""

import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

import flint
from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "d8_wall_band_20261204"))
from check_finite import pair_hamiltonian
sys.path.insert(0, str(HERE.parent / "d8_arbitrary_chirality_20261207"))
from audit_intervals import band_velocity, cayley_determinant, disk_cover, lower_decimal


def trimer_transfer(n, penalty):
    """Solve the trimer's two (2n+1)-state rails over Q, with aligned readouts."""
    size = 2*n + 1
    rail = fmpq_mat(size, size)
    for i in range(size):
        rail[i, i] = 4 + (penalty if i >= n else 0) + int(i == n)
    for start, end, hop in ((0, n, fmpq(-1, 2)), (n, size, -1)):
        for i in range(start, end - 1):
            rail[i, i + 1] = rail[i + 1, i] = hop
    rail[0, n] = rail[n, 0] = -1
    pair = pair_hamiltonian(rail, rail)
    source = fmpq_mat(size*size, 1)
    source[(size - 1)*size, 0] = 1
    response = pair.solve(source)
    left = fmpq_mat(size*size, n)
    right = fmpq_mat(size*size, n)
    for i, other in product(range(n), range(size)):
        a, b = i*size + other, other*size + i
        left[a, i], right[b, i] = response[a, 0], response[b, 0]
    return -2 * left.transpose() * pair.solve(right), response[(size - 1)*size, 0]


def selector(n, penalty, junction):
    """The improved seven-state bounds, with w=1/2 and termination +1."""
    d = penalty + 6
    short_gap = fmpq(2, 3 * (penalty + 9)**(2*n))
    ordinary = fmpq(1, d**(2*n + 1))
    express = fmpq(4**(n + 2), d**(2*n + 5))
    upper = 2 * fmpq(1, penalty**(2*n + 2)) + (ordinary + express)/(1 - fmpq(4, d*d))
    kappa = 5 * upper
    nu = (2*junction - kappa*(n+3)) / 3
    rho = nu + kappa
    margins = (kappa - 4*upper, 2*short_gap - n*kappa - 4*upper,
               rho - n*kappa - 4*upper, 2*junction - rho - n*kappa - 2*upper)
    if not (nu > 0 and min(margins) > 0):
        raise ArithmeticError("scalar trimer inequalities failed")
    return nu, min(margins)


def check_projection(n):
    """Check both marker interfaces and all physical currents on a cell ring."""
    for data in product("01", repeat=n):
        word = ("W", "W", "W") + data
        actual = {}
        for i, x in enumerate(word):
            j = (i+1) % len(word)
            y = word[j]
            if (x, y) not in (("0", "1"), ("1", "0")):
                continue
            new = list(word)
            new[i], new[j] = y, x
            actual[tuple(new)] = int(y) - int(x)
        expected = {}
        for i, (x, y) in enumerate(zip(data, data[1:])):
            if x != y:
                new = data[:i] + (y, x) + data[i+2:]
                expected[("W", "W", "W") + new] = int(y) - int(x)
        assert actual == expected
    return 2**n


def weak_coefficient_box(matrix, angles, strength, chord):
    """Keep the determinant signs at brackets around all 2n central momenta."""
    width = (chord / 8).lower()
    largest_norm = arb(0)
    for angle in angles:
        for end in (angle - width, angle + width):
            q = (end / 2).tan()
            # M(q)=(1+q^2) H(k), with H already in |T00| units.
            inverse = (1 + q*q) * matrix(q).inv()
            row_sum = max(sum(abs(z) for z in row).upper() for row in inverse.tolist())
            largest_norm = max(largest_norm, row_sum)
    if not largest_norm.is_finite():
        raise ArithmeticError("unresolved bracket-end inverse")
    tolerance = fmpq(1, 10)
    while not 3 * strength * arb(tolerance) * largest_norm < 1:
        tolerance /= 10
    return dict(independent_relative_radius_e_and_chi=str(tolerance),
                pair_chord_lower_through_box=lower_decimal((chord - 4*width).lower()))


def certificate(n, penalty, exponent, disk_bits):
    transfer, junction = trimer_transfer(n, penalty)
    scale = -transfer[0, 0]
    assert scale > 0
    nu, wall_margin = selector(n, penalty, junction)
    strength = arb(fmpq(1, 10**exponent) / scale)
    normalized_real, _ = cayley_determinant(arb_mat(transfer), -strength, arb(0))
    real_points = disk_cover(normalized_real, disk_bits)
    polynomial, matrix = cayley_determinant(arb_mat(transfer), -strength, strength)
    roots = disk_cover(polynomial, disk_bits)
    derivative = polynomial.derivative()
    speeds = [band_velocity(derivative, matrix, q) for q in roots]
    right_movers = sum(v > 0 for v in speeds)
    left_movers = sum(v < 0 for v in speeds)
    if not right_movers or right_movers != left_movers or right_movers + left_movers != len(roots):
        raise ArithmeticError("no crossings, or crossing directions are unresolved")
    angles = [2*q.atan() for q in roots]
    pairs = [a+b for a, b in combinations_with_replacement(angles, 2)]
    chord = min((2 * abs(((a-b)/2).sin())).lower() for a, b in combinations(pairs, 2))
    assert chord > 0
    box = weak_coefficient_box(matrix, angles, strength, chord) if len(roots) == 2*n else {}
    return dict(n=n, period=n+3, D=penalty, e_and_chi=f"1e-{exponent}",
                abs_T00=arb(scale).str(18), nu=arb(nu).str(18),
                scalar_defect_lower_in_tau_units=lower_decimal(arb(wall_margin).lower()),
                projected_words=check_projection(n), simple_crossings=len(roots),
                simple_crossings_real_seed_same_e=len(real_points),
                right_movers=right_movers, left_movers=left_movers, unordered_pair_sums_including_doubles=len(pairs),
                minimum_pair_chord_lower=lower_decimal(chord),
                min_abs_cell_velocity_in_tau_g2_units_lower=lower_decimal(
                    min(abs(v*arb(scale)).lower() for v in speeds)),
                min_abs_cell_velocity_in_abs_T00_units_lower=lower_decimal(min(abs(v).lower() for v in speeds)),
                cell_momenta=[a.str(22) for a in angles],
                signed_cell_velocities_in_abs_T00_units=[v.str(20) for v in speeds], **box)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=3, type=int, action="append", metavar=("N", "D", "E"),
                        help="use e=chi=10^(-E) in units of tau g squared")
    parser.add_argument("--bits", type=int, default=1536)
    parser.add_argument("--disk-bits", type=int, default=240)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = args.bits
    cases = args.case or [(n, 8*(n+1), exponent)
                          for n, exponent in enumerate((15, 23, 31, 40, 48, 57, 66), start=2)]
    data = dict(python_flint=flint.__version__, arb_bits=ctx.prec, disk_bits=args.disk_bits,
                mass=4, walk="1/2", express_hop=1, termination=1,
                cases=[certificate(*row, args.disk_bits) for row in cases])
    if not args.case:
        for row in data["cases"]:
            assert row["right_movers"] == row["n"]
            assert row["simple_crossings_real_seed_same_e"] == 2*row["n"]
        data["higher_field_comparison"] = certificate(5, 48, 39, args.disk_bits)
        assert data["higher_field_comparison"]["simple_crossings"] == 8
    encoded = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
