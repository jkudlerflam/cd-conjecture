"""Independent interval witnesses for the unit-termination physical rail.

Requires python-flint 0.9.0.  All arithmetic that certifies a claim is
outward-rounded.  The complex root solver only supplies centers for an
explicit complete Rouché test.  Run with --help for the input conventions.
"""

import argparse
from decimal import Decimal
from itertools import combinations, combinations_with_replacement
import json
from math import comb
from pathlib import Path
import sys

import flint
from flint import acb, acb_mat, acb_poly, arb, arb_mat, arb_poly, ctx, fmpq


def physical_transfer(n, defect):
    """Eliminate path blocks of h⊗I+I⊗h in Arb, with V=1, a=4, w=1/2."""
    m = n + 2
    size = 2 * m
    # The one-carrier tree is a path after reversing the data rail.
    # D_j has path coordinate m-1-j, X_j has path coordinate m+j.
    diag = [4] * m + [4 + defect + 1] + [4 + defect] * (m - 1)
    edge = [-arb(1) / 2] * (m - 1) + [arb(-1)] * m
    path = arb_mat(size, size)
    unit = arb_mat(size, size)
    for p in range(size):
        path[p, p] = diag[p]
        unit[p, p] = 1
        if p < size - 1:
            path[p, p + 1] = path[p + 1, p] = edge[p]

    inverse_pivots = []
    for p, energy in enumerate(diag):
        pivot = path + energy * unit
        if p:
            pivot -= edge[p - 1] ** 2 * inverse_pivots[-1]
        inverse_pivots.append(pivot.inv())

    def pair_solve(rhs):
        # Each block is indexed by the coordinate of the second carrier.
        forward = []
        for p, block in enumerate(rhs):
            reduced = block - edge[p - 1] * forward[-1] if p else block
            forward.append(inverse_pivots[p] * reduced)
        for p in reversed(range(size - 1)):
            forward[p] -= edge[p] * (inverse_pivots[p] * forward[p + 1])
        return forward

    source = [arb_mat(size, 1) for _ in range(size)]
    source[-1][m - 1, 0] = 1
    x = pair_solve(source)
    right = [arb_mat(size, n) for _ in range(size)]
    for p, rhs in enumerate(right):
        for j in range(n):
            rhs[m - 1 - j, j] = x[p][m - 1 - j, 0]
    response = pair_solve(right)
    return_rows = []
    for i in range(n):
        p = m - 2 - i  # The left conversion is at D_{i+1}.
        row = -2 * (x[p].transpose() * response[p])
        return_rows.append(row.tolist()[0])
    return arb_mat(return_rows)


def cayley_determinant(transfer, onsite, current):
    """Interpolate the real degree-2n numerator for z=(1+iq)/(1-iq)."""
    n = transfer.nrows()
    scale = abs(transfer[0, 0])
    if not scale > 0:
        raise ArithmeticError("unresolved transfer scale")
    t = acb_mat(transfer / scale)
    h = acb_mat(n, n)
    for i in range(n):
        h[i, i] = onsite
        if i + 1 < n:
            h[i, i + 1], h[i + 1, i] = acb(0, current), acb(0, -current)
    sym = t + t.transpose()
    terms = h + sym, acb(0, 2) * (t - t.transpose()), h - sym

    def matrix(q):
        return terms[0] + q * terms[1] + q**2 * terms[2]

    def real_det(a):
        d = a.det()
        if not d.imag.contains(0):
            raise ArithmeticError("Hermitian determinant inconsistency")
        return d.real

    # Chebyshev nodes reduce cancellation in scalar interpolation.
    count = 2 * n + 1
    nodes = [(arb.pi() * (2 * j + 1) / (2 * count)).cos() for j in range(count)]
    values = [real_det(matrix(q)) for q in nodes]
    poly = arb_poly.interpolate(nodes, values, algorithm="newton")
    coefficients = poly.coeffs()
    infinity = real_det(terms[2])
    if infinity.contains(0) or len(coefficients) != count:
        raise ArithmeticError("uncertified degree or projective infinity")
    coefficients[-1] = coefficients[-1].intersection(infinity)
    return acb_poly(coefficients), matrix


def disk_cover(poly, root_bits):
    """Certify one root per disk by linear-term dominance on the boundary."""
    # Treat the solver output as guesses. Rouché and disjointness below
    # certify the result even if the solver were to supply incorrect guesses.
    tolerance = arb((1, -root_bits - 12))
    guesses = poly.roots(tol=tolerance, maxprec=ctx.prec)
    degree = poly.degree()
    disks = []
    real_brackets = []
    for guess in guesses:
        center = guess.mid()
        radius = arb((1, -root_bits)) * (1 + abs(center)).upper()
        real = bool(abs(center.imag) < radius / 4)
        if real:
            center = acb(center.real)
        elif not abs(center.imag) > radius:
            raise ArithmeticError("disk cannot be classified as real or nonreal")
        # Horner for all coefficients of P(center+x), with certified balls.
        shifted = [poly[degree]]
        for j in reversed(range(degree)):
            shifted = ([poly[j] + center * shifted[0]]
                       + [a + center * b for a, b in zip(shifted, shifted[1:])]
                       + [shifted[-1]])
        remainder = abs(shifted[0]) + sum(abs(shifted[j]) * radius**j
                                          for j in range(2, degree + 1))
        if not abs(shifted[1]) * radius > remainder:
            raise ArithmeticError("failed Rouché inequality; increase precision")
        disks.append((center, radius))
        if real:
            # A disk centered on the real axis with one zero counted with
            # multiplicity in a real polynomial contains a simple real zero.
            real_brackets.append(arb(center.real, radius))
    if len(disks) != degree or any(not abs(a - b) > r + s
                                   for (a, r), (b, s) in combinations(disks, 2)):
        raise ArithmeticError("disks do not give a disjoint complete cover")
    return sorted(real_brackets, key=lambda q: q.mid().fmpq())


def lower_decimal(value):
    middle, radius, exponent = map(int, value.mid_rad_10exp(17))
    return str(Decimal(f"{middle - radius}e{exponent}").normalize())


def band_velocity(polynomial_derivative, matrix, q):
    """Bound the slope from one principal minor and the kernel vector."""
    m = matrix(q)
    n = m.nrows()
    for omitted in reversed(range(n)):
        keep = [i for i in range(n) if i != omitted]
        pivot = acb_mat([[m[i, j] for j in keep] for i in keep])
        determinant = pivot.det()
        if determinant.real.contains(0):
            continue
        if not determinant.imag.contains(0):
            raise ArithmeticError("nonreal Hermitian principal minor")
        column = acb_mat([[m[i, omitted]] for i in keep])
        # At the root the full kernel vector has omitted coordinate 1
        # and restricted coordinates -pivot^{-1} column. The adjugate
        # is its normalized outer product times the certified minor.
        restricted = pivot.solve(column, algorithm="lu")
        norm_squared = 1 + sum(abs(x)**2 for x in restricted.entries())
        trace_adjugate = determinant.real * norm_squared
        # M(q)=(1+q^2)H(k), dk/dq=2/(1+q^2). Both Jacobian factors cancel.
        velocity = polynomial_derivative(q).real / (2 * trace_adjugate)
        if not velocity.contains(0):
            return velocity
    raise ArithmeticError("no certified velocity on this bracket")


def certificate(n, exponent, root_bits):
    defect = 4**(n + 4)
    t = physical_transfer(n, defect)
    strength = arb(fmpq(1, 10**exponent))
    polynomial, matrix = cayley_determinant(t, strength, strength)
    points = disk_cover(polynomial, root_bits)
    derivative = polynomial.derivative()
    velocities = [band_velocity(derivative, matrix, q) for q in points]
    positive = sum(v > 0 for v in velocities)
    negative = sum(v < 0 for v in velocities)
    if positive + negative != len(points) or positive != negative:
        raise ArithmeticError("unbalanced or unresolved physical crossing directions")
    # Test momentum sums directly in a periodic coordinate, through their
    # angle differences. No enumeration or approximation of algebraic pair
    # products enters this test.
    angles = [2 * q.atan() for q in points]
    sums = [x + y for x, y in combinations_with_replacement(angles, 2)]
    minimum = min((2 * abs(((x - y) / 2).sin())).lower() for x, y in combinations(sums, 2))
    if not minimum > 0:
        raise ArithmeticError("unresolved or repeated momentum sum")
    # The physical spacing selector's simple sufficient inequality.
    m = n + 2
    lower = fmpq(2, 3 * (2 * defect + 12)**(2 * (m - 1)))
    upper = (2 + fmpq(4**m, defect)) / defect**(2 * m)
    if not 2 * lower > (5 * m + 5) * upper:
        raise ArithmeticError("scalar spacing inequality failed")
    return {"n": n, "D": str(defect), "equal_u_chi_in_abs_T00_units": f"1e-{exponent}",
            "abs_T00": abs(t[0, 0]).str(20), "complete_complex_disks": polynomial.degree(),
            "nonreal_projective_roots": polynomial.degree() - len(points),
            "simple_physical_crossings": len(points), "right_movers": positive, "left_movers": negative,
            "minimum_abs_cell_velocity_in_abs_T00_units_lower": lower_decimal(min(abs(v).lower() for v in velocities)),
            "unordered_sums_including_doubles": len(sums), "comparisons": comb(len(sums), 2),
            "minimum_periodic_chord_lower": lower_decimal(minimum),
            "scalar_spacing_inequality": True, "cell_momentum_balls": [a.str(24) for a in angles]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=2, type=int, action="append", metavar=("N", "E"),
                        help="u=chi=10^(-E) |T00|; default is the four archived rows")
    parser.add_argument("--bits", type=int, default=3584)
    parser.add_argument("--root-bits", type=int, default=768)
    parser.add_argument("--check-grid", action="store_true",
                        help="compare two small Arb transfers to the original rational grid (needs SymPy)")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = args.bits
    cases = args.case or [(11, 41), (18, 72), (25, 90), (32, 120)]
    if any(n < 2 for n, _ in cases):
        parser.error("the crossing certificate expects at least two orbitals")
    data = {"python_flint": flint.__version__, "arb_working_bits": ctx.prec,
            "disk_radius_relative_bits": args.root_bits, "termination": 1,
            "mass": 4, "hop": "1/2"}
    if args.check_grid:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "d8_wall_band_20261204"))
        from check_finite import transfer
        for n in (3, 6):
            d = 4**(n + 4)
            enclosed = physical_transfer(n, d)
            exact = transfer(n, d, termination=1)
            if not all(enclosed[i, j].contains(arb(exact[i, j]))
                       for i in range(n) for j in range(n)):
                raise ArithmeticError("block solve and exact two-carrier solve disagree")
        data["rational_grid_matches_n"] = [3, 6]
    data["examples"] = [certificate(*case, args.root_bits) for case in cases]
    encoded = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
