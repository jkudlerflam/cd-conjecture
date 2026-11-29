"""Tiny integral and gap-DP checks for the exact determinant heat kernel.

Integrates only to tau=4 in float64 and supplies the tail from complete tiny
spectra. This validates normalization, NOT a scalable susceptibility method.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(key, "1")

from pathlib import Path
import hashlib
import json
import time

import numpy as np
from scipy.integrate import quad

import determinant_time as heat


def constrained_gap_dp(N, ell):
    """Two lowest subset energies at fixed cardinality and residue.

    Prefix recursion is exact as combinatorics; numerical trigonometric
    energies are not outward enclosed, so the returned gap is numerical.
    Keeping two subset paths (rather than two distinct energy values)
    removes the unique ground subset in ell=0 even with excited degeneracy.
    """
    L = 2 * N
    _, energies, E0, _ = heat.shifted_grid(N, ell)
    residue = (ell + N * (L - 1) // 2) % L
    dp = [[[] for _ in range(L)] for _ in range(N + 1)]
    dp[0][0] = [0.0]
    for k, energy in enumerate(energies):
        for count in range(min(k + 1, N), 0, -1):
            for r in range(L):
                taken = [value + float(energy) for value in dp[count - 1][(r - k) % L]]
                dp[count][r] = sorted(dp[count][r] + taken)[:2]
    minima = dp[N][residue]
    gap = minima[1 if ell == 0 else 0] - E0
    if ell == 0:
        assert abs(minima[0] - E0) < 2e-14
    assert gap > 0
    return float(gap), minima


def conditioning(N, ell, tau, exact_connected):
    L = 2 * N
    M, energies, E0, alpha = heat.shifted_grid(N, ell)
    W = M / L
    residue = (ell + N * (L - 1) // 2) % L
    weights = np.exp(-tau * (energies - E0 / N))
    terms, conditions = [], []
    for s in range(L):
        phases = np.exp(2j * np.pi * s * np.arange(L) / L)
        B = (W * (weights * phases)) @ W.conj().T
        terms.append(np.linalg.det(B) * np.exp(-2j * np.pi * s * residue / L))
        conditions.append(float(np.linalg.cond(B)))
    ground_weight = N * alpha**2 if ell == 0 else 0.0
    total_exact = exact_connected + ground_weight
    # The exact normalized root mean equals total_exact*N/L**2.
    amplification = float(np.mean(np.abs(terms))) * L**2 / (N * total_exact)
    largest_condition = max(conditions)
    return {
        "N": N, "ell": ell, "tau": tau,
        "max_B_condition_estimate": largest_condition if np.isfinite(largest_condition) else None,
        "root_filter_amplification_estimate": amplification,
        "ground_subtraction_amplification": total_exact / exact_connected,
        "scope": "Numerical conditioning diagnostics; exact denominator taken from complete tiny spectrum",
    }


def main():
    started = time.perf_counter()
    here = Path(__file__).resolve().parent
    independent_path = here.parent / "audit/independent_checks.json"
    independent = {row["N"]: row for row in json.loads(independent_path.read_text())["baths"]}
    rows, diagnostics = [], []
    for N in (4, 6):
        for ell in range(N):
            weights, gaps, state_count = heat.enumerated_spectrum(N, ell)
            dp_gap, lowest_two_energies = constrained_gap_dp(N, ell)
            assert abs(dp_gap - min(gaps)) < 2e-14
            cutoff = 4.0
            integral, quad_error = quad(lambda tau: heat.filtered_kernel(N, ell, tau).real,
                                        0, cutoff, epsabs=2e-12, epsrel=2e-12)
            exact_tail = float(np.dot(weights / gaps, np.exp(-cutoff * gaps)))
            exact_gamma = float(np.sum(weights / gaps))
            known_gamma = independent[N]["gamma"][ell]
            kernel_cut = float(np.dot(weights, np.exp(-cutoff * gaps)))
            tail_bound_KT = kernel_cut / dp_gap
            tail_bound_K0 = float(weights.sum()) * np.exp(-dp_gap * cutoff) / dp_gap
            assert exact_tail <= tail_bound_KT * (1 + 1e-12)
            assert exact_tail <= tail_bound_K0 * (1 + 1e-12)
            estimate = integral + exact_tail
            assert abs(estimate - exact_gamma) < 2e-11
            assert abs(estimate - known_gamma) < 2e-11
            rows.append({
                "N": N, "ell": ell, "state_count": state_count,
                "cutoff": cutoff, "gap_DP": dp_gap,
                "gap_full_spectrum": float(min(gaps)),
                "lowest_two_subset_energies": lowest_two_energies,
                "filtered_integral_to_cutoff": integral,
                "quadrature_reported_absolute_error": quad_error,
                "exact_tiny_spectrum_tail": exact_tail,
                "numerical_tail_bound_KT_over_gap": tail_bound_KT,
                "numerical_tail_bound_K0_exponential": float(tail_bound_K0),
                "integral_plus_exact_tail": estimate,
                "complete_Bethe_gamma": exact_gamma,
                "independent_gap_bath_gamma": known_gamma,
                "error_against_independent_gap_bath": abs(estimate - known_gamma),
            })
            for tau in (4.0, 16.0):
                exact = float(np.dot(weights, np.exp(-tau * gaps)))
                diagnostics.append(conditioning(N, ell, tau, exact))
    report = {
        "scope": "N4/N6 short-time determinant integral plus exact enumerated tail; no scalable large-N integral or interval certification",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "kernel_source_sha256": hashlib.sha256(Path(heat.__file__).read_bytes()).hexdigest(),
        "independent_gamma_source": str(independent_path),
        "independent_gamma_source_sha256": hashlib.sha256(independent_path.read_bytes()).hexdigest(),
        "rows": rows, "conditioning": diagnostics,
        "max_integrated_error_vs_independent_gap": max(row["error_against_independent_gap_bath"] for row in rows),
        "seconds": time.perf_counter() - started,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in ("rows", "conditioning")}, indent=2))


if __name__ == "__main__":
    main()
