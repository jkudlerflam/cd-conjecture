"""Small, reproducible coefficient and Fermi-channel checks for Team C.

This is a bounded two-cell calculation, not many-cell scaling or a CFT fit.
It reuses the literal d=9 bond/cluster implementation, and independently
matches its second conversion coefficient to the physical carrier symbol.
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
PREVIOUS = REPO / "contrib/markerless_uniform_matching_20261118"
sys.path.insert(0, str(PREVIOUS))
from cluster import Cluster, fock_extract, clock_field  # noqa: E402


def matrix(A):
    A = np.asarray(A)
    return {"real": A.real.tolist(), "imaginary": A.imag.tolist()}


def decode(A):
    return np.array(A["real"]) + 1j * np.array(A["imaginary"])


def wedge(vectors):
    """Rows are orbital pairs, columns are distinct Fermi-branch pairs."""
    opairs = list(combinations(range(vectors.shape[0]), 2))
    bpairs = list(combinations(range(vectors.shape[1]), 2))
    W = np.array([[vectors[i, a] * vectors[j, b]
                   - vectors[i, b] * vectors[j, a]
                   for a, b in bpairs] for i, j in opairs])
    return opairs, bpairs, W


def main():
    start = time.monotonic()
    point_path = HERE.parent / "matching/diagnostic.json"
    point = json.loads(point_path.read_text())
    n = point["n"]
    assert n == 2
    params = {key: point[key] for key in
              ("q", "w", "D", "td", "Delta", "phiA", "phiB", "psiA", "psiB")}
    params["g"] = 0.
    literal = Cluster(n, 2, params)
    # The degree-six pilot took 0.041 s; extending these same 2448-state
    # sparse solves remains a bounded local calculation.
    degree_max = 16
    series = literal.conversion_series(degree_max)
    degrees = list(range(0, degree_max + 1, 2))
    extracted = {degree: fock_extract(series[degree], 2 * n)
                 for degree in degrees}
    h2 = extracted[2]["quadratic"]
    T = decode(point["T_normalized"]) / point["D"] ** (2 * n + 2)
    M = decode(point["M_normalized"]) / point["D"] ** (2 * n + 2)
    scale = point["zeta"] * la.norm(T)
    hopping_error = la.norm(h2[:n, n:] - point["zeta"] * T) / scale
    onsite_error = la.norm(h2[:n, :n] + h2[n:, n:] - point["zeta"] * M) / scale
    assert hopping_error < 1e-11
    assert onsite_error < 1e-9
    assert la.norm(extracted[2]["quartic"]) / scale < 1e-9
    # The number-conserving g^4 coefficient has at most four fermion legs.
    higher4 = la.norm(extracted[4]["higher"], 2)
    assert higher4 < 1e-9 * la.norm(extracted[4]["quartic_operator"], 2)

    roots = point["roots"]
    k = np.array([r["k"] for r in roots])
    u = np.column_stack([decode(r["eigenvector"]) for r in roots])
    two_cell_vectors = np.vstack((u, u * np.exp(1j * k)))
    orbital_pairs, branch_pairs, W = wedge(two_cell_vectors)
    assert orbital_pairs == [tuple(p) for p in extracted[4]["pair_indices"]]
    U4 = extracted[4]["quartic"]
    Gamma4 = W.conj().T @ U4 @ W
    # One onsite readout contribution per cell.  This coefficient multiplies h_L^2.
    _, _, W1 = wedge(u)
    field = clock_field(n, point["q"])
    readout_U = np.array([[-2 * field["C"][0, 1]]])
    Gamma_readout = W1.conj().T @ readout_U @ W1

    def angle(x):
        return float(abs(np.angle(np.exp(1j * x))))

    offdiagonal = []
    for out_index, in_index in combinations(range(len(branch_pairs)), 2):
        a, b = branch_pairs[out_index]
        c, d = branch_pairs[in_index]
        mismatch = angle(k[c] + k[d] - k[a] - k[b])
        offdiagonal.append({
            "outgoing_pair": [a, b], "incoming_pair": [c, d],
            "momentum_mismatch": mismatch,
            "conversion_vertex_over_lambda2_g4": matrix(Gamma4[out_index, in_index]),
            "conversion_absolute_over_lambda2_g4": float(abs(Gamma4[out_index, in_index])),
            "conversion_vertex_over_W_g2": matrix(Gamma4[out_index, in_index] / point["s0"]),
            "readout_vertex_over_hL2": matrix(Gamma_readout[out_index, in_index]),
            "readout_absolute_over_hL2": float(abs(Gamma_readout[out_index, in_index])),
        })
    offdiagonal.sort(key=lambda row: row["momentum_mismatch"])
    assert offdiagonal[0]["outgoing_pair"] == [0, 3]
    assert offdiagonal[0]["incoming_pair"] == [1, 2]
    assert offdiagonal[0]["conversion_absolute_over_lambda2_g4"] > 100 * higher4

    speed = np.array([abs(r["slope"]) for r in roots])
    direction = np.array([np.sign(r["slope"]) for r in roots])
    E4 = np.zeros((2*n, 2*n), dtype=float)
    EL1 = np.zeros_like(E4)
    for pair_index, (a, b) in enumerate(branch_pairs):
        E4[a, b] = E4[b, a] = direction[a] * direction[b] * Gamma4[pair_index, pair_index].real / (2*np.pi)
        EL1[a, b] = EL1[b, a] = direction[a] * direction[b] * Gamma_readout[pair_index, pair_index].real / (2*np.pi)
    rescale = 1 / np.sqrt(speed)
    # These norms omit the separate quadratic and filled-sea self-energy corrections.
    forward_conversion = la.norm((E4 / point["s0"]) * np.outer(rescale, rescale), 2)
    forward_readout = la.norm(EL1 * np.outer(rescale, rescale), 2)
    # Check the new source and mixed bounds on the literal cluster at
    # nonzero conversion g; no one-particle proxy is used here.
    finite_g = .13
    finite_literal = Cluster(n, 2, dict(params, g=finite_g))
    finite_parts = finite_literal.coefficients()
    source_distortion = finite_literal.V @ finite_literal.R(finite_literal.F @ finite_literal.P)
    q = point["q"]
    Bsum = n*(n+1)/(2*(1-q*q)) + n*q*q/(1-q*q)**2
    beta = np.sqrt(2*point["zeta"])
    G, delta = 3., .5
    source_norm = la.norm(source_distortion, 2)
    mixed_norm = la.norm(finite_parts["mixed"], 2)
    mixed_bound_new = 8*n*point["zeta"]/G**2 + 4*point["zeta"]*Bsum/G
    mixed_bound_old = 8*n*point["zeta"]/G**2 + 8*n*np.sqrt(point["zeta"])/(delta*G)
    assert source_norm <= beta*Bsum
    assert mixed_norm <= mixed_bound_new
    out = {
        "status": "bounded literal coefficient extraction and physical Fermi projection; no IR/CFT theorem",
        "params": params, "epsilon": point["epsilon"], "n": n,
        "literal_even_charge_states": len(literal.states),
        "normalization": "K2=lambda^2(K20+g^2 K22+g^4 K24+g^6 K26+...); restricted ordered orbital-pair tensor has no extra 1/4",
        "branch_pair_order": branch_pairs,
        "roots": roots,
        "independent_quadratic_matching": {
            "hopping_relative_error": float(hopping_error),
            "onsite_relative_error": float(onsite_error),
            "K22_nonquadratic_norm": float(la.norm(extracted[2]["quartic_operator"] + extracted[2]["higher"], 2)),
        },
        "conversion": {str(degree): {
            "full_coefficient": matrix(series[degree]),
            "scalar": matrix(extracted[degree]["scalar"]),
            "quadratic": matrix(extracted[degree]["quadratic"]),
            "pair_indices": extracted[degree]["pair_indices"],
            "quartic": matrix(extracted[degree]["quartic"]),
            "higher_body_remainder_norm": float(la.norm(extracted[degree]["higher"], 2)),
            "full_coefficient_norm": float(la.norm(series[degree], 2)),
            "quartic_operator_norm": float(la.norm(extracted[degree]["quartic_operator"], 2)),
        } for degree in degrees},
        "clock_C": field["C"].tolist(),
        "clock_visibility_log_derivatives": (field["visibility_derivative"] / point["zeta"]).tolist(),
        "onsite_Fermi_wedge": matrix(W1),
        "two_cell_Fermi_wedge": matrix(W),
        "conversion_Gamma_over_lambda2_g4": matrix(Gamma4),
        "readout_Gamma_over_hL2": matrix(Gamma_readout),
        "offdiagonal_channels_by_mismatch": offdiagonal,
        "forward_only_relative_Gaussian_norms": {
            "conversion_eta_over_g2": float(forward_conversion),
            "readout_eta_over_hL2_divided_by_W": float(forward_readout),
            "scope": "direct tree-level forward matrices only; not total dressed E",
        },
        "finite_g_readout_mixed_bound_check": {
            "g": finite_g, "chi_factored_out": True,
            "Bsum": Bsum, "beta": float(beta),
            "literal_source_derivative_norm": float(source_norm),
            "new_source_derivative_bound": float(beta*Bsum),
            "literal_full_mixed_coefficient_norm": float(mixed_norm),
            "new_mixed_bound": float(mixed_bound_new),
            "old_mixed_bound": float(mixed_bound_old),
            "bound_improvement_factor": float(mixed_bound_old/mixed_bound_new),
        },
        "input_sha256": {str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (point_path, Path(__file__), PREVIOUS / "cluster.py", PREVIOUS.parent / "markerless_all_n_20261118/model.py")},
        "runtime_seconds": time.monotonic() - start,
    }
    (HERE / "checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"runtime_seconds": out["runtime_seconds"], "matching": out["independent_quadratic_matching"],
                      "dangerous_channel": offdiagonal[0], "forward_norms": out["forward_only_relative_Gaussian_norms"]}, indent=2))


if __name__ == "__main__":
    main()
