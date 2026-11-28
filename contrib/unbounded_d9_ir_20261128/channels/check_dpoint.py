"""Independent full-finite-g quartic projection for Team D's diagnostic.

This point is outside the proved modified-family selector schedule.
All reported energy coefficients multiply lambda^2.  No running-RG or
many-cell inference is made from this local calculation.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from pathlib import Path
from itertools import combinations
import hashlib
import json
import sys
import time
import numpy as np
import scipy.linalg as la

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "contrib/markerless_uniform_matching_20261118"))
from cluster import Cluster, fock_extract, clock_field  # noqa: E402
from check_channels import matrix, decode, wedge  # noqa: E402


def main():
    start = time.monotonic()
    source = HERE.parent / "matching/d_team_point.json"
    point = json.loads(source.read_text())
    c = Cluster(point["n"], 2, point["parameters"])
    # Deliberately exclude the field here: it appears once per cell in the
    # root reference, not twice from embedding two edge contributions.
    K2 = c.coefficients(field_scale=0.)["K2"]
    K2 = (K2 + K2.conj().T) / 2
    fock = fock_extract(K2, 2 * point["n"])
    independent_U_error = la.norm(fock["quartic"] - decode(point["K2_quartic_pair_tensor"]), 2)
    independent_h_error = la.norm(fock["quadratic"] - decode(point["K2_quadratic_bond"]), 2)
    assert independent_U_error < 1e-16
    assert independent_h_error < 1e-16
    reference = point["finite_g_vacuum_extracted_quadratic"]
    roots = reference["roots"]
    k = np.array([r["k"] for r in roots])
    u = np.column_stack([decode(r["eigenvector"]) for r in roots])
    opairs, bpairs, W = wedge(np.vstack((u, u * np.exp(1j * k))))
    assert opairs == [tuple(pair) for pair in fock["pair_indices"]]
    Gamma = W.conj().T @ fock["quartic"] @ W
    Gamma = (Gamma + Gamma.conj().T) / 2
    slopes = np.array([r["slope"] for r in roots])
    speeds = abs(slopes)
    E = np.zeros((4, 4))
    for pair_index, (a, b) in enumerate(bpairs):
        E[a, b] = E[b, a] = np.sign(slopes[a] * slopes[b]) * Gamma[pair_index, pair_index].real / (2*np.pi)
    eta = la.norm(E / np.sqrt(np.outer(speeds, speeds)), 2)
    assert la.norm(Gamma - decode(point["chiral_projection"]["Gamma"]), 2) < 1e-16
    assert abs(eta - point["chiral_projection"]["relative_forward_operator_norm"]) < 1e-10
    channels = []
    for out_index, in_index in combinations(range(len(bpairs)), 2):
        a, b = bpairs[out_index]
        d, e = bpairs[in_index]
        mismatch = abs(np.angle(np.exp(1j * (k[d] + k[e] - k[a] - k[b]))))
        ell = np.zeros(4, dtype=int)
        ell[[a, b]] += 1
        ell[[d, e]] -= 1
        channels.append({
            "outgoing_pair": [a, b], "incoming_pair": [d, e],
            "momentum_mismatch": float(mismatch),
            "neutral_integer_squared_norm": int(ell @ ell),
            "four_distinct_branches": len({a, b, d, e}) == 4,
            "Gamma_over_lambda2": matrix(Gamma[out_index, in_index]),
            "absolute_Gamma_over_vmin": float(abs(Gamma[out_index, in_index]) / speeds.min()),
            "absolute_Gamma_over_2pi_vmin": float(abs(Gamma[out_index, in_index]) / (2*np.pi*speeds.min())),
        })
    channels.sort(key=lambda row: row["momentum_mismatch"])
    quartet_channels = [row for row in channels if row["four_distinct_branches"]]
    assert len(quartet_channels) == 3
    _, _, W1 = wedge(u)
    clock = clock_field(point["n"], point["parameters"]["q"])
    GammaL1 = W1.conj().T @ np.array([[-2*clock["C"][0, 1]]]) @ W1
    physical_trials = []
    for lam in point["trial_lambdas"]:
        physical_trials.append({
            "lambda": lam,
            "hL": lam**2 * point["chi"],
            "physical_vmin_cell": lam**2 * speeds.min(),
            "physical_vmin_site": (point["n"]+1) * lam**2 * speeds.min(),
            "first_quartet_absolute_conversion_coefficient": lam**2 * abs(decode(quartet_channels[0]["Gamma_over_lambda2"])),
            "first_quartet_absolute_readout_coefficient": (lam**2*point["chi"])**2 * abs(GammaL1[2, 3]),
        })
    out = {
        "status": "independently reproduced literal finite-g K2 Fermi-channel projection; invariant-sector diagnostic only",
        "parameters": point["parameters"], "chi": point["chi"],
        "normalization": "quadratic and finite-g K2 quartic energies multiply lambda^2; readout Gamma below multiplies hL^2",
        "independent_U_operator_error": float(independent_U_error),
        "independent_quadratic_operator_error": float(independent_h_error),
        "branch_pair_order": bpairs,
        "Gamma_over_lambda2": matrix(Gamma), "E_forward_over_lambda2": matrix(E),
        "forward_only_relative_Gaussian_norm": float(eta),
        "full_quartic_operator_norm_over_vmin": float(la.norm(fock["quartic_operator"], 2)/speeds.min()),
        "higher_body_operator_norm_over_vmin": float(la.norm(fock["higher"], 2)/speeds.min()),
        "all_distinct_pair_channels": channels,
        "four_distinct_branch_quartets": quartet_channels,
        "derivative_free_nonforward_quartet_momentum_margin": quartet_channels[0]["momentum_mismatch"],
        "strict_pair_sum_margin_including_repetitions": reference["delta4"],
        "strict_margin_warning": "The closest strict comparison is (3,3) versus (1,1); its derivative-free wedge is zero and its integer vector has squared norm 8, so it is not a marginal norm-squared-4 quartet.",
        "readout_Gamma_over_hL2": matrix(GammaL1),
        "physical_trials": physical_trials,
        "independent_scope_limits": [
            "Projected direct quartic E omits filled-sea and running self-energy.",
            "Lambda^4 connected three-cell terms and all-order remainder are not controlled here.",
            "This point violates the proved q<=1/4,w<=1/2,Delta=3 schedule; no ground-sector selection or CFT certificate transfers.",
        ],
        "source_sha256": {str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (source, Path(__file__), HERE / "check_channels.py")},
        "runtime_seconds": time.monotonic() - start,
    }
    (HERE / "dpoint_checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"runtime_seconds": out["runtime_seconds"], "eta_forward": eta,
                      "quartets": quartet_channels, "strict_delta4": reference["delta4"],
                      "physical_trials": physical_trials}, indent=2))


if __name__ == "__main__":
    main()
