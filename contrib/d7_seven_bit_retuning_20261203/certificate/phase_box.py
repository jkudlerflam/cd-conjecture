"""Exclude twelve unit roots near a real seven-bit tuple, with unrestricted imaginary swaps."""
import argparse
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from certify import hopping, literal, lower_decimal, physical_matrices


def generators(data):
    n = data["n"]
    zero = {"n": n, "mass": data["mass"], "mu": "0", "eta": "0",
            "kappaL": ["0", "0"], "kappaR": ["0", "0"]}
    base = {**data, "kappaL": [data["kappaL"][0], "0"], "kappaR": [data["kappaR"][0], "0"]}
    real = [physical_matrices(base)[0]]
    for key in ("mu", "eta", "kappaL", "kappaR"):
        value = "1" if key in ("mu", "eta") else ["1", "0"]
        real.append(physical_matrices({**zero, key: value})[0])
    for key in ("kappaL", "kappaR"):
        real.append(acb(0, -1) * physical_matrices({**zero, key: ["0", "1"]})[0])
    return real


def raw_coefficients(n, mass, gen):
    t = acb_mat(hopping(n, mass))
    determinant = t.det()
    ti = t.inv()
    xs = [ti*g for g in gen]
    tr = [x.trace() for x in xs]
    # The index 0 denotes the real onsite matrix at the input center.
    # Indices 1..4 multiply the real displacements, 5 and 6 the imaginary swaps times i.
    entries = {("linear", i): determinant * v for i, v in enumerate(tr)}
    for i in range(7):
        for j in range(i, 7):
            value = tr[i]*tr[j] - (xs[i]*xs[j]).trace()
            if i == j:
                value /= 2
            entries[i, j] = determinant * value
    entries["constant"] = determinant * (ti*t.transpose()).trace() + entries[0, 0]
    return determinant, entries


def mass_enclosures(data, radius):
    """Cauchy coefficient bounds from roots of unity on a complex mass circle."""
    n = data["n"]
    center = literal(data["mass"])
    gen = generators(data)
    d0, raw0 = raw_coefficients(n, center, gen)
    values = {j: (g/d0).real for j, g in raw0.items()}
    if radius.is_zero():
        return values
    outer, sample, order = literal("0.002"), literal("0.0001"), 80
    if not (radius > 0 and radius < sample):
        raise ValueError("require a positive mass radius below 0.0001")
    gap = center - 2*(arb.pi() / (n + 2)).cos() - outer
    if not gap > 0:
        raise ValueError("outer mass circle must stay in the resolvent domain")
    carrier_norm = 2 / (2*gap)**3
    gen_norm = max(sum(abs(g[i, j]) for j in range(n)).upper()
                   for g in gen for i in range(n))
    # For real generator matrices at most two enter each difference defining
    # a quadratic coefficient. Their 1- and infinity-norms agree (absolute symmetry).
    # On |z|=1 each such determinant is bounded by (2||T||+2 gen_norm)^n.
    uniform = 8 * (2*carrier_norm + 2*gen_norm)**n
    observed = {key: arb(0) for key in values}
    observed_det = arb(0)
    for k in range(order//2 + 1):
        # Conjugate matrices give the other half of the sampling circle.
        angle = 2*arb.pi()*k/order
        z = acb(angle.cos(), angle.sin())
        d, raw = raw_coefficients(n, center + sample*z, gen)
        observed_det = max(observed_det, abs(d - d0).upper())
        for key, mid in values.items():
            observed[key] = max(observed[key], abs(raw[key] - mid*d).upper())
    u, v, w = radius/sample, sample/outer, radius/outer
    alias = v**order/(1-v**order) * w/(1-w) + w**order/(1-w)

    def deviation(max_samples, maximum_on_disk):
        return max_samples*u/(1-u) + maximum_on_disk*alias

    det_lower = abs(d0) - deviation(observed_det, uniform)
    if not det_lower > 0:
        raise ArithmeticError("top harmonic may vanish on the mass interval")
    result = {}
    for key, mid in values.items():
        width = deviation(observed[key], (1 + abs(mid))*uniform) / det_lower
        result[key] = mid + arb(0, width.upper())
    return result


def exclude(data, mass_radius, real_radius):
    f = mass_enclosures(data, mass_radius)
    displ = arb(0, real_radius.upper())
    square = arb(0).union(real_radius**2)
    mixed = arb(0, (real_radius**2).upper())
    a1 = f["linear", 0] + sum(displ*f["linear", i] for i in range(1, 5))
    a2 = f["constant"] + sum(displ*f[0, i] + square*f[i, i] for i in range(1, 5))
    a2 += sum(mixed*f[i, j] for i in range(1, 5) for j in range(i + 1, 5))
    left, right = (f[0, j] + sum(displ*f[i, j] for i in range(1, 5)) for j in (5, 6))
    if right.contains(0):
        raise ArithmeticError("transverse phase direction unresolved")
    alpha = -left/right
    q = f["linear", 6]
    p = f["linear", 5] + alpha*q
    ss = -(f[5, 5] + alpha*f[5, 6] + alpha**2*f[6, 6])
    sv = -(f[5, 6] + 2*alpha*f[6, 6])
    vv = -f[6, 6]
    denom = abs(right) - 12*abs(q)
    if not denom > 0:
        raise ArithmeticError("second harmonic does not bound the transverse phase")
    u0 = ((12*abs(a1) + 79) / denom).upper()
    u1 = (12*abs(p) / denom).upper()
    e0 = 12*(abs(a1) + abs(q)*u0) + 79 + abs(vv)*u0**2
    e1 = 12*(abs(p) + abs(q)*u1) + abs(sv)*u0 + 2*abs(vv)*u0*u1
    e2 = abs(sv)*u1 + abs(vv)*u1**2
    d0, d2 = abs(a2) - e0, abs(ss) - e2
    if not (a2*ss > 0 and d0 > 0 and d2 > 0):
        raise ArithmeticError("uniform quadratic signs unresolved")
    upper = (e1**2 / (4*d0*d2)).upper()
    if not upper < 1:
        raise ArithmeticError("quadratic permits a possible solution on this box")
    return {"normalized_constant_lower_abs": lower_decimal(d0), "quadratic_term_lower": lower_decimal(d2),
            "discriminant_ratio_upper": upper.str(15)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--mass-radius", required=True)
    parser.add_argument("--real-radius", required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 768
    data = json.loads(args.input.read_text())
    if data["n"] != 7:
        parser.error("this certificate uses seven bits")
    mass_radius, real_radius = literal(args.mass_radius), literal(args.real_radius)
    if mass_radius < 0 or real_radius < 0:
        parser.error("box radii must be nonnegative")
    report = {"physical_center": data, "absolute_mass_radius": args.mass_radius,
              "absolute_radius_each_real_control": args.real_radius,
              "imaginary_controls": "all of R^2", "working_precision_bits": ctx.prec,
              **exclude(data, mass_radius, real_radius)}
    encoded = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
