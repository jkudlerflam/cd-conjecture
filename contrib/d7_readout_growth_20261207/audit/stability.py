"""Sufficient joint mass/weak-control box for the six-bit chiral member."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from flint import acb, arb, ctx

from certify_point import CONTRIB, HERE, matrices, upper_decimal
from harmonic_box import PRIOR, clock_generators, scalar
from certify import hopping, lower_decimal, real_value, sign


def round_budget(x):
    # Retain a short exact decimal below a positive budget.
    lo = F(str(x.lower().fmpq()))
    assert lo > 0
    power = len(str(lo.numerator))-len(str(lo.denominator))-2
    unit = F(10)**power
    rational = (lo//unit)*unit
    return str(Decimal(rational.numerator)/Decimal(rational.denominator))


def secant_bound(n, center):
    # R=(2aI-A)^-1 has nonnegative entries with R'=-2R² and R''=8R³.
    # Each -T_ij is a sum of nonnegative products of three entries of R.
    # Hence T_ij is increasing and concave above the path radius.
    step = scalar("0.0001")
    assert center-2*step > 2*(arb.pi()/(n+2)).cos()
    secant = (hopping(n, center-step)-hopping(n, center-2*step))/step
    assert all(secant[i, j] > 0 for i in range(n) for j in range(n))
    norm = max(sum(secant[i,j]+secant[j,i] for j in range(n)).upper() for i in range(n))
    return norm, step


def stability(path, proof, guard_denominator=2048):
    ctx.prec = 768
    point = json.loads(path.read_text())
    rational = json.loads(proof.read_text())
    assert rational["physical_controls"] == point and rational["Fermi_points"] == 12
    m, t = matrices(point)
    n = point["n"]
    guards, centers, gaps = [], [], []
    u = arb(1)/guard_denominator
    rotation = acb(1-u*u, 2*u)/(1+u*u)
    chord_radius = 2*u/(1+u*u).sqrt()
    for i, root in enumerate(rational["roots"]):
        lo, hi = map(F, root["bracket"])
        q = scalar((lo+hi)/2)
        abscissa = (1-q*q) if root["chart"] == "tan" else (q*q-1)
        center = acb(abscissa, 2*q)/(1+q*q)
        assert scalar(hi-lo) < chord_radius
        centers.append(center)
        signs, record = [], []
        for z in (center*rotation.conjugate(), center*rotation):
            h = m + z*t + z.conjugate()*t.transpose()
            det = real_value(h.det())
            h_inv = h.inv()
            gap = min(1/sum(abs(h_inv[p,j]) for j in range(n)).upper() for p in range(n))
            assert gap > 0 and sign(det)
            signs.append(sign(det))
            gaps.append(gap.lower())
            record.append({"determinant_sign": sign(det),
                           "smallest_abs_eigenvalue_lower": lower_decimal(gap)})
        assert signs[0]*signs[1] == -1
        guards.append({"root": i, "cayley_midpoint": str((lo+hi)/2),
                       "chart": root["chart"], "left_right": record})
    floor = min(gaps)
    weak_generators = clock_generators(n)
    fields = [weak_generators[i] for i in (0,1,4)]
    swaps = weak_generators[2:4]
    weak_lipschitz = max((sum(abs(g[i,i]) for g in fields) +
                          arb(2).sqrt()*sum(abs(g[i,j]) for g in swaps for j in range(n))).upper()
                         for i in range(n))
    mass_lipschitz, step = secant_bound(n, scalar(point["mass"]))
    weak = round_budget(floor/(2*weak_lipschitz))
    mass = round_budget(floor/(2*mass_lipschitz))
    used = weak_lipschitz*scalar(weak) + mass_lipschitz*scalar(mass)
    assert scalar(mass) < step and used < floor
    root_gap = min(abs(x-y).lower() for x,y in combinations(centers, 2)) - 2*chord_radius
    products = [x*y for x,y in combinations_with_replacement(centers, 2)]
    pair_gap = min(abs(x-y).lower() for x,y in combinations(products, 2)) - 4*chord_radius
    assert root_gap > 0 and pair_gap > 0
    files = [Path(__file__).resolve(), HERE/"certify_point.py", HERE/"harmonic_box.py",
             HERE/"physical_wr1.py", PRIOR/"certify.py", proof, path]
    return {"scope": "Sufficient simultaneous box of independent variations in the normalized leading symbol.",
            "source_sha256": {str(f.relative_to(CONTRIB)): sha256(f.read_bytes()).hexdigest() for f in files},
            "exact_weak_halfwidth_each": weak, "exact_mass_halfwidth": mass,
            "weak_coordinates": ["mu", "eta", "zeta", "Re kappaL", "Re kappaR", "Im kappaL", "Im kappaR"],
            "root_count_in_box": 12, "simple_roots": True, "unordered_pair_products": len(products),
            "sufficient_root_chord_lower_in_box": lower_decimal(root_gap),
            "sufficient_pair_chord_lower_in_box": lower_decimal(pair_gap),
            "guard_rotation_cayley_t": f"1/{guard_denominator}",
            "unit_circle_guard_chord_radius_upper": upper_decimal(chord_radius),
            "minimum_guard_gap_lower": lower_decimal(floor),
            "weak_norm_lipschitz_upper": upper_decimal(weak_lipschitz),
            "mass_norm_lipschitz_upper": upper_decimal(mass_lipschitz),
            "mass_secant_step": "0.0001", "joint_norm_budget_upper": upper_decimal(used),
            "remaining_guard_gap_lower": lower_decimal(floor-used), "guards": guards}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("rational_certificate", type=Path)
    p.add_argument("-o", "--output", type=Path)
    args = p.parse_args()
    encoded = json.dumps(stability(args.input.resolve(), args.rational_certificate.resolve()), indent=2)+"\n"
    if args.output:
        args.output.write_text(encoded)
    else:
        print(encoded, end="")
