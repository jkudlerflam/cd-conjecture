"""Exclude ten unit roots on physical control faces of the original seven-bit bond.

Arb builds the Laurent coefficients as explicit polynomials in the two
physical fields and the real and imaginary exchange components. Real
coefficients may vary near the specified face. All allowed imaginary
amplitudes are compactified and covered with interval arithmetic.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import comb
from pathlib import Path
import sys

from flint import acb, arb, ctx


OLD = Path(__file__).resolve().parents[2] / "d7_seven_bit_retuning_20261203"
sys.path.insert(0, str(OLD / "certificate"))
from certify import literal, physical_matrices


N = 7


def harmonics(mass):
    zero = dict(n=N, mass=mass, mu="0", eta="0",
                kappaL=["0", "0"], kappaR=["0", "0"])
    _, t = physical_matrices(zero)
    weights = [2 * ((j + 1) * arb.pi() / 9).sin()**2 / 9 for j in range(8)]
    p = [sum(weights[j+1:]) for j in range(N)]
    # A key has a low nibble for the Bloch exponent plus N and one nibble
    # each for powers of uL,uR,ReL,ReR,ImL,ImR. Integer ranges fit exactly.
    steps = [1 << (4 * (j + 1)) for j in range(6)]
    level = {0: {N: arb(1)}}
    for i in range(N):
        following = {}
        for mask, polynomial in level.items():
            for j in range(N):
                if mask & (1 << j):
                    continue
                sign = (-1)**((mask >> (j+1)).bit_count())
                terms = [(1, t[i, j].real), (-1, t[j, i].real)]
                if i == j:
                    terms += [(steps[0], p[i]), (steps[1], 1-p[i])]
                if abs(i-j) == 1:
                    k = min(i, j)
                    left, right = p[k+1], 1-p[k]
                    terms += [(steps[2], left), (steps[3], right),
                              (steps[4], (j-i) * left), (steps[5], (j-i) * right)]
                target = following.setdefault(mask | (1 << j), {})
                for step, weight in terms:
                    weight = sign * weight
                    for key, value in polynomial.items():
                        k = key + step
                        target[k] = target.get(k, 0) + weight * value
        level = following
    rows = [dict() for _ in range(N+1)]
    full = level[(1 << N)-1]
    for key, coeff in full.items():
        q = (key % 16)-N
        if q < 0:
            continue
        powers = tuple((key >> (4*j)) % 16 for j in range(1, 7))
        imaginary_degree = sum(powers[4:])
        assert sum(powers) <= N-q
        assert (coeff - (-1)**imaginary_degree * full.get(key-2*q, 0)).contains(0)
        rows[q][powers] = (-1)**(imaginary_degree//2) * coeff
    assert abs(rows[7][(0,)*6]) > 0
    return rows


def binomial(n, j):
    return comb(n, j) if 0 <= j <= n else 0


def ceiling(q):
    j = N-q
    b0, b1, b2, b3, b4 = (binomial(10, j-i) for i in range(5))
    return (b2, b1+b3+10*b2, b0+b4+10*(b1+b3)+55*b2)


def check_physical(rows, mass):
    """Check signs, both physical fields and exchange orientation against the grid."""
    data = dict(n=7, mass=mass, mu="-0.125", eta="0.375",
                kappaL=["0.0625", "-0.375"], kappaR=["0.25", "0.125"])
    onsite, t = physical_matrices(data)
    controls = list(map(literal, ["0.25", data["mu"], data["kappaL"][0],
                                  data["kappaR"][0], data["kappaL"][1], data["kappaR"][1]]))
    fourier = []
    for table in rows:
        value = acb(0)
        for powers, coeff in table.items():
            term = coeff
            for x, k in zip(controls, powers):
                term *= x**k
            value += acb(0, term) if sum(powers[4:]) % 2 else term
        fourier.append(value)
    for z in (acb(2), acb(-1, 1)/2, acb(1, 3)/4):
        full = fourier[0] + sum(v*z**q + v.conjugate()/z**q for q, v in enumerate(fourier[1:], 1))
        assert full.overlaps((onsite + z*t + t.transpose()/z).det())
    return 3


def ball(lo, hi):
    def cv(v):
        return arb(v.numerator) / v.denominator
    return cv(lo).union(cv(hi))


def shifted(powers, real_centers, widths):
    """Binomial expansion in independent real displacements divided by widths."""
    axes = []
    for p, x, r in zip(powers, real_centers, widths):
        axes.append([(k, comb(p, k) * x**(p-k) * r**k)
                     for k in range(p+1)
                     if (not r.is_zero() or k == 0) and (not x.is_zero() or k == p)])
    for a, b, c, d in product(*axes):
        yield (a[0], b[0], c[0], d[0]), a[1] * b[1] * c[1] * d[1]


def parameter_rows(rows, centers, widths, free):
    # First sum exact ball coefficients for each centered real monomial.
    # Then enclose its effect on the entire real box. Keeping coefficients of
    # the phase polynomials separate avoids high-harmonic cancellation errors.
    def value(x):
        return arb(x.numerator) / x.denominator if isinstance(x, Fraction) else literal(x)
    centers, widths = list(map(value, centers)), list(map(value, widths))
    coefficients = []
    expand = cache(lambda p: list(shifted(p, centers, widths)))
    for table in rows:
        real_polys = defaultdict(dict)
        for powers, coeff in table.items():
            if any(powers[i] and i not in free for i in (4, 5)):
                continue
            imag = sum(powers[4:]) % 2
            active_powers = tuple(powers[i] for i in free)
            fixed_powers = tuple(0 if i in free else powers[i] for i in range(4))
            target = real_polys[active_powers, imag]
            for exp, factor in expand(fixed_powers):
                target[exp] = target.get(exp, 0) + coeff * factor
        result = {}
        for key, real_poly in real_polys.items():
            prediction = real_poly.pop((0,)*4, arb(0))
            remainder = sum(abs(c).upper() for c in real_poly.values())
            result[key] = prediction + arb(0, remainder)
        coefficients.append(result)
    return coefficients


def project(rows, chart, dominant_sign):
    # U is max(1, |free parameters|), h=1/U. Multiply F_q by h^(7-q).
    output = []
    for q, table in enumerate(rows):
        projected = defaultdict(lambda: 0)
        for (active, component), coefficient in table.items():
            deg = list(active)
            if chart >= 0:
                coefficient = coefficient * dominant_sign**deg[chart]
                deg[chart] = N - q - sum(active)
            key = (tuple(deg), component)
            projected[key] += coefficient
        output.append([(k[0], k[1], v) for k, v in projected.items()])
    return output


def abs_coeff(table, powers):
    real, imag = 0, 0
    for degrees, component, coeff in table:
        term = coeff
        for axis, degree in enumerate(degrees):
            if degree:
                term *= powers[axis][degree]
        if component:
            imag += term
        else:
            real += term
    return abs(acb(real, imag))


def cover(rows, chart, free, max_depth, dominant_sign=1):
    terms = project(rows, chart, dominant_sign)
    whole = (Fraction(-1), Fraction(1))
    positive = (Fraction(0), Fraction(1))
    start = [whole] * len(free)
    if chart >= 0:
        start[chart] = positive
    # Simultaneous reversal of all imaginary coefficients conjugates the
    # harmonics at fixed real coefficients and preserves their magnitudes.
    if chart < 0 or free[chart] < 4:
        imag = next((i for i, index in enumerate(free) if index >= 4), None)
        if imag is not None:
            start[imag] = positive
    queue = [(start, 0)]
    depth_hist, witnesses = Counter(), Counter()
    while queue:
        domain, depth = queue.pop()
        powers = [[arb(1)] + [ball(lo, hi)**d for d in range(1, 8)] for lo, hi in domain]
        h = [arb(1)] * 8 if chart < 0 else powers[chart]
        rhs = [abs_coeff(terms[q], powers).upper() for q in (5, 6, 7)]
        for q in range(4, -1, -1):
            bound = sum(c * high * h[high_q-q].upper()
                        for c, high, high_q in zip(ceiling(q), rhs, (5, 6, 7)))
            if abs_coeff(terms[q], powers) > bound:
                depth_hist[depth] += 1
                witnesses[q] += 1
                break
        else:
            if depth >= max_depth:
                return {"unresolved_box": [[str(a), str(b)] for a, b in domain]}
            axis = max(range(len(domain)), key=lambda j: domain[j][1]-domain[j][0])
            lo, hi = domain[axis]
            mid = (lo+hi)/2
            for half in ((lo, mid), (mid, hi)):
                child = domain[:]
                child[axis] = half
                queue.append((child, depth+1))
    fraction = sum(Fraction(n, 2**d) for d, n in depth_hist.items())
    assert fraction == 1
    return {"covered_fraction": str(fraction), "leaves_by_witness_q": dict(sorted(witnesses.items())),
            "leaves": sum(witnesses.values()), "maximum_depth": max(depth_hist)}


def cases(original):
    from decimal import Decimal
    base = [str(Decimal(original["mu"]) + Decimal(original["eta"])), original["mu"],
            original["kappaL"][0], original["kappaR"][0]]
    for i, name in enumerate(("delete_uL", "delete_uR", "delete_LL", "delete_RR")):
        centers = list(base)
        centers[i] = "0"
        yield name, i, centers, ([4, 5] if i < 2 else [7-i])
        if i >= 2:
            yield name + "_free_swap", i, centers, [5-i, 7-i]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--radius", default="0.001")
    p.add_argument("--cases", nargs="*")
    p.add_argument("--max-depth", type=int, default=38)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if Fraction(args.radius) < 0:
        raise ValueError("require nonnegative real halfwidth")
    ctx.prec = 256
    original = json.loads((OLD / "witnesses" / "five_modes.json").read_text())
    coefficients = harmonics(original["mass"])
    report = dict(mass=original["mass"], precision_bits=ctx.prec, radius=args.radius,
                  coordinates=["uL", "uR", "Re_kappaL", "Re_kappaR", "Im_kappaL", "Im_kappaR"],
                  independent_grid_determinant_checks=check_physical(coefficients, original["mass"]),
                  cases={})
    for name, i, centers, free in cases(original):
        if (args.cases and name not in args.cases) or (not args.cases and name.endswith("_free_swap")):
            continue
        widths = [args.radius] * 4
        widths[i] = "0"
        for j in free:
            if j < 4:
                centers[j] = widths[j] = "0"
        phase = parameter_rows(coefficients, centers, widths, free)
        charts = {"central": cover(phase, -1, free, args.max_depth)}
        for axis, index in enumerate(free):
            for s in ((1, -1) if index < 4 else (1,)):
                charts[f"axis{index}_sign{s}"] = cover(phase, axis, free, args.max_depth, s)
        excluded = all("covered_fraction" in value for value in charts.values())
        report["cases"][name] = dict(real_centers=centers, real_widths=widths, unrestricted_indices=free,
                                      charts=charts, excludes_ten=excluded)
        print(name, excluded, charts, flush=True)
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
