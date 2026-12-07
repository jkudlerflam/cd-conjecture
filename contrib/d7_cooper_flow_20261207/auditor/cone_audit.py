"""Check all cone faces and compare entry with the independently compiled current tensor."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from current_audit import REPO, integrate, physical_projection, shell_equation, unpack


TEAM = REPO / "contrib/d7_cooper_flow_20261207"


def walls():
    low, high = Q(45, 100), Q(55, 100)
    p_cap, f_cap = Q(1, 20), Q(1, 40)
    r_min, r_max = 4*low-3*p_cap**2, 4*high+3*p_cap**2
    lower_ab = 1-low*(low+3*high+3*p_cap**2)
    upper_ab = 1+3*p_cap**2-high*(high+3*low-3*p_cap**2)
    lower_c = Q(99, 100)-low*(2*high+2*low+3*p_cap**2)
    upper_c = 1-high*(2*low+2*high-3*p_cap**2)
    # At max off-ray magnitude M, each cubic source is at most M or M^2 in
    # projective coordinates. Exactly one contracted node uses P24 for an
    # edge with one dominant endpoint. No term uses it for a spectator pair.
    touching_pair = high+3*f_cap + 1+2*p_cap - r_min
    spectator_pair = 4*f_cap + 3*p_cap - r_min
    spectator_diagonal = 4*p_cap**2-r_min*f_cap
    spectator_mixed = p_cap**2-r_min*f_cap
    assert min(lower_ab, lower_c) > 0
    assert max(upper_ab, upper_c, touching_pair, spectator_pair, spectator_diagonal, spectator_mixed) < 0
    return {key: str(value) for key, value in dict(
        r_lower=r_min, r_upper=r_max, a_or_b_lower_wall_derivative_lower=lower_ab,
        a_or_b_upper_wall_derivative_upper=upper_ab, c_lower_wall_derivative_lower=lower_c,
        c_upper_wall_derivative_upper=upper_c, single_dominant_pair_dini_over_M_upper=touching_pair,
        spectator_pair_dini_over_M_upper=spectator_pair,
        spectator_diagonal_wall_dini_upper=spectator_diagonal, other_forward_wall_dini_upper=spectator_mixed,
        uniform_spectator_pair_suppression_power=-touching_pair/r_max).items()}


def raw_tensor_at(checkpoint):
    k, v, f, _, c = physical_projection(65)
    v = v / 1e-16
    labels, index, beta = shell_equation(v, k)
    initial = np.array([f[i,j] if i == l and j == m else c[i,l] for i,j,l,m in labels]) / 1e-4
    sol = integrate(initial, beta, 150, 2e-12)
    t = brentq(lambda t: sol.sol(t)[-1]-10*float(checkpoint), 0, 150)
    state = sol.sol(t)
    f, p = unpack(np.exp(state[-2])*state[:-2], v, index)
    p24 = p[1,3]
    a, b, h = -f[1,1]/p24, -f[3,3]/p24, f[1,3]/p24
    p[1,3] = p[3,1] = 0
    f[1,1] = f[3,3] = f[1,3] = f[3,1] = 0
    return dict(P24=float(10*p24), a=float(a), b=float(b), c=float(h),
                other_P_ratio_absolute_upper=float(np.max(abs(p))/p24),
                other_F_ratio_absolute_upper=float(np.max(abs(f))/p24))


def evaluate(file):
    cert = json.loads(file.read_text())
    row = cert["records"]["79/128"]["P24_cone"]
    assert row["entered"]
    assert Q(row["P24"][0]) > 0
    assert Q(".99") < Q(row["rho24"][0]) < Q(row["rho24"][1]) <= 1
    for name in ["a", "b", "c"]:
        lo, hi = map(Q, row[name])
        assert Q(".45") < lo <= hi < Q(".55")
    assert Q(row["other_P_ratio_absolute_upper"]) < Q(1,20)
    assert Q(row["other_F_ratio_absolute_upper"]) < Q(1,40)
    numerical = raw_tensor_at(Q(79,128))
    for name, value in numerical.items():
        if isinstance(row[name], list):
            assert float(Q(row[name][0])) < value < float(Q(row[name][1]))
        else:
            assert value < float(Q(row[name]))
    late = max(map(Q, cert["records"]))
    upper = min(Q(r["pole_time_at_most"]) for r in cert["records"].values() if "pole_time_at_most" in r)
    assert late < upper
    return dict(file_sha256=hashlib.sha256(file.read_bytes()).hexdigest(), scale=cert["scale"],
                verified_entry_time="79/128", walls=walls(), independent_45_tensor_at_entry=numerical,
                rigorous_entry_from_25_coordinate_enclosure=row,
                rigorous_pole_lower_from_verified_existence=str(late),
                rigorous_pole_upper_from_cubic=str(upper))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=TEAM / "flow/escape.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(evaluate(args.certificate), indent=2, allow_nan=False) + "\n")
