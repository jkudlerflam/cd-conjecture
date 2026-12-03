"""Prove a twelve-root exclusion over both imaginary swaps at fixed real controls."""
import argparse
import json
from pathlib import Path

from flint import arb, ctx

from certify import lower_decimal, physical_matrices
from harmonic_test import first_harmonics


def phase_slice(data):
    def matrices(left, right):
        return physical_matrices({**data, "n": 7, "kappaL": [data["kappaL"][0], left],
                                  "kappaR": [data["kappaR"][0], right]})

    onsite, t = matrices("0", "0")
    tinv = t.inv()
    y = tinv * t.transpose()
    origin = tinv * onsite
    left = tinv * (matrices("1", "0")[0] - onsite)
    right = tinv * (matrices("0", "1")[0] - onsite)
    a = first_harmonics(origin, y)
    l = first_harmonics(origin + left, y)
    r = first_harmonics(origin + right, y)
    # l and r are coefficients of the imaginary parts. M(-u,-v) = conjugate(M(u,v)).
    # Im A2 is linear; selecting alpha makes it exactly zero along (s,alpha*s).
    alpha = -l[1].imag / r[1].imag
    axis = left + alpha * right
    along = first_harmonics(origin + axis, y)
    mixed = first_harmonics(origin + axis + right, y)
    c, p, q = r[1].imag, along[0].imag, r[0].imag
    denom = abs(c) - 12 * abs(q)
    assert denom > 0
    a1 = abs(a[0].real)
    u0 = ((12*a1 + 79) / denom).upper()
    u1 = (12*abs(p) / denom).upper()
    # When x=|s|, these estimates imply |v| <= u0+u1*x and |A2| <= h0+h1*x.
    h0 = 12*(a1 + abs(q)*u0) + 79
    h1 = 12*(abs(p) + abs(q)*u1)

    def real_quadratic(index):
        constant = a[index].real
        ss = along[index].real - constant
        vv = r[index].real - constant
        sv = mixed[index].real - constant - ss - vv
        return constant, ss, sv, vv

    a2, ss, sv, vv = real_quadratic(1)
    e0 = h0 + abs(vv)*u0**2
    e1 = h1 + abs(sv)*u0 + 2*abs(vv)*u0*u1
    e2 = abs(sv)*u1 + abs(vv)*u1**2
    common = {"alpha": alpha.str(12), "transverse_intercept_upper": u0.str(12),
              "transverse_slope_upper": u1.str(12)}
    d0, d2 = abs(a2) - e0, abs(ss) - e2
    if not (d0 > 0 and d2 > 0):
        raise ArithmeticError("quadratic test inconclusive at these real controls")
    if a2 * ss > 0:
        ratio = e1**2 / (4*d0*d2)
        if not ratio < 1:
            raise ArithmeticError("quadratic test allows a phase interval")
        return {**common, "excluded_by": "harmonic 5",
                "discriminant_ratio": ratio.str(12)}

    if not a2 * ss < 0:
        raise ArithmeticError("quadratic sign unresolved")
    # Solve both boundary quadratics with positive leading coefficients.
    # The lower endpoint uses a cancellation-free expression for the positive root.
    lo = (2*d0 / (e1 + (e1**2 + 4*(abs(ss) + e2)*d0).sqrt())).lower()
    hi = ((e1 + (e1**2 + 4*d2*(abs(a2) + e0)).sqrt()) / (2*d2)).upper()
    vmax = (u0 + u1*hi).upper()
    # The real part of A3 is also a constant plus a quadratic: the terms
    # of odd total degree in the two imaginary controls are imaginary.
    a3, ss3, sv3, vv3 = real_quadratic(2)
    abs_a3 = abs(a3 + ss3*(lo**2).union(hi**2)) - abs(sv3)*hi*vmax - abs(vv3)*vmax**2
    ceiling = 66*(a1**2 + (abs(p)*hi + abs(q)*vmax)**2).sqrt() + 584
    if not abs_a3 > ceiling:
        raise ArithmeticError("third harmonic allows a phase interval")
    return {**common, "excluded_by": "harmonics 5 and 4",
            "necessary_abs_imag_kappaL_between": [lo.str(15), hi.str(15)],
            "necessary_abs_transverse_upper": vmax.str(15),
            "harmonic4_over_necessary_ceiling_lower_bound": lower_decimal(abs_a3 / ceiling)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 768
    prior = Path(__file__).resolve().parents[2] / "d7_larger_n_20261129" / "audit"
    results = []
    sources = args.inputs or [prior / "input_n6_chiral.json", prior / "input_n6_high_mass.json"]
    for source in sources:
        loaded = json.loads(source.read_text())
        records = [row["best"]["data"] for row in loaded] if isinstance(loaded, list) else [loaded]
        for index, data in enumerate(records):
            results.append({"source_of_real_controls": source.name, "source_index": index,
                            "carrier_mass": data["mass"], "payload_bits": 7,
                            "imaginary_controls": "all of R^2", **phase_slice(data)})
    encoded = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
