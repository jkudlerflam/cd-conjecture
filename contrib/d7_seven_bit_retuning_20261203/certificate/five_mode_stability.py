"""Certify a five-mode, nonresonant parameter box inside the six-mode exclusion."""
import json
from pathlib import Path

from flint import acb, arb, ctx

from certify import (certify, chart, determinant_polynomial, literal, lower_decimal,
                     physical_matrices, real_roots, real_value, sign)
from phase_box import exclude


def mass_lipschitz(n, mass_lower):
    """Bound 2||dT/da|| using the two-dimensional path eigenbasis."""
    angle = arb.pi()/(n + 2)
    levels = [2*(j*angle).cos() for j in range(1, n + 2)]
    weights = [2*(j*angle).sin()**2/(n + 2) for j in range(1, n + 2)]
    resolvent_norm = 1 / (2*mass_lower - 2*levels[0])
    source_norm_squared = sum(weights[i]*weights[j] / (2*mass_lower - a - b)**2
                              for i, a in enumerate(levels) for j, b in enumerate(levels))
    return 24*resolvent_norm**2*source_norm_squared


def main():
    ctx.prec = 768
    source = Path(__file__).resolve().parents[1] / "witnesses" / "five_modes.json"
    data = json.loads(source.read_text())
    n = data["n"]
    center = certify(data)
    if center["real_fermi_points"] != 10 or not center["all_pair_sums_distinct"]:
        raise ArithmeticError("center does not certify five distinct modes")
    half_width, weak_radius, mass_radius = map(literal, ("0.0006", "3e-14", "1e-20"))
    # This enclosing box permits arbitrary imaginary swaps and fewer than twelve roots.
    exclude(data, literal("0.00005"), literal("0.0002"))
    onsite, t = physical_matrices(data)
    _, axis, matrices, zero, infinity = chart(onsite, t)
    roots, _ = real_roots(determinant_polynomial(matrices, zero, infinity), 144)
    momenta = [axis.arg() + 2*q.atan() for q in roots]
    adjacent = momenta[1:] + [momenta[0] + 2*arb.pi()]
    if not all(b - a > 2*half_width for a, b in zip(momenta, adjacent)):
        raise ArithmeticError("crossing arcs intersect")
    gaps = []
    for k in momenta:
        endpoint_signs = []
        for endpoint in (k - half_width, k + half_width):
            z = acb(endpoint.cos(), endpoint.sin())
            h = onsite + z*t + z.conjugate()*t.transpose()
            endpoint_signs.append(sign(real_value(h.det())))
            inverse = h.inv()
            inverse_frobenius = sum(abs(v)**2 for v in inverse.entries()).sqrt()
            gaps.append((1/inverse_frobenius).lower())
        if endpoint_signs[0] * endpoint_signs[1] != -1:
            raise ArithmeticError("arc endpoints lack opposite signs")
    lip = mass_lipschitz(n, literal(data["mass"]) - mass_radius)
    error = (2 + 2*arb(2).sqrt())*weak_radius + lip*mass_radius
    if not error < min(gaps):
        raise ArithmeticError("endpoint gaps do not control this box")
    chord = literal(center["minimum_pair_sum_chord_lower_bound"]) - 4*half_width
    if not chord > 0:
        raise ArithmeticError("perturbed pair-sum separations unresolved")
    print(json.dumps({"center": source.name, "working_precision_bits": ctx.prec,
                      "absolute_radius_each_of_six_weak_quadratures": "3e-14",
                      "absolute_mass_radius": "1e-20", "arc_half_width_radians": "0.0006",
                      "endpoints_checked": len(gaps), "endpoint_gap_lower": lower_decimal(min(gaps)),
                      "mass_lipschitz_upper": lip.upper().str(15),
                      "joint_symbol_perturbation_upper": error.upper().str(15),
                      "simple_fermi_points_throughout": 10, "distinct_unordered_pair_sums": 55,
                      "pair_sum_chord_lower_throughout": lower_decimal(chord)}, indent=2))


if __name__ == "__main__":
    main()
