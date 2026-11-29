"""Tiny validation of a roots-filtered Cauchy--Binet contact kernel.

This is an exploratory polynomial-size determinant representation, not a
validated large-N susceptibility integrator. The large-time float64
cancellation/conditioning is deliberately measured instead of hidden.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(key, "1")

from itertools import combinations
from pathlib import Path
import hashlib
import json
import time

import numpy as np


def shifted_grid(N, ell):
    L = 2 * N
    integers = np.arange(L) - (L - 1) / 2
    q = 2 * np.pi * ell / N
    momenta = (2 * np.pi * integers + q) / L
    ground = 2 * np.pi * (np.arange(N) - (N - 1) / 2) / L
    y = np.arange(1, L - 1)
    M = np.exp(-1j * np.outer(ground, y)) @ np.exp(1j * np.outer(y, momenta))
    E0 = float(-2 * np.cos(ground).sum())
    alpha = 0.5 - 1 / (2 * N * N * np.sin(np.pi / (2 * N))**2)
    return M, -2 * np.cos(momenta), E0, alpha


def filtered_kernel(N, ell, tau):
    """N< x_0, exp[-tau(H-E0)] Pi_q x_0 > via L small determinants."""
    if N % 2:
        raise ValueError("This formula is currently scoped to even N=V")
    L = 2 * N
    M, energy, E0, alpha = shifted_grid(N, ell)
    W = M / L
    residue = (ell + N * (L - 1) // 2) % L
    terms = []
    # Distribute exp(E0*tau) over the N determinant factors. This avoids
    # an unnecessary separate exponentially large/small scalar product.
    weights = np.exp(-tau * (energy - E0 / N))
    for s in range(L):
        phases = np.exp(2j * np.pi * s * np.arange(L) / L)
        B = (W * (weights * phases)) @ W.conj().T
        value = np.linalg.det(B) * np.exp(-2j * np.pi * s * residue / L)
        terms.append(value)
    connected = (L * L / N) * np.mean(terms)
    if ell == 0:
        connected -= N * alpha**2
    return complex(connected)


def enumerated_spectrum(N, ell):
    """Complete tiny Bethe sum, retaining every particle-hole sector."""
    L = 2 * N
    M, energy, E0, alpha = shifted_grid(N, ell)
    residue = (ell + N * (L - 1) // 2) % L
    norm = N * L**(N - 1)
    weights, gaps = [], []
    state_count = 0
    for indices in combinations(range(L), N):
        if sum(indices) % L != residue:
            continue
        state_count += 1
        gap = float(energy[list(indices)].sum() - E0)
        form = np.linalg.det(M[:, indices]) / norm
        if abs(gap) < 1e-12:
            assert ell == 0 and abs(abs(form) - alpha) < 1e-13
            continue
        assert gap > 0
        weights.append(N * abs(form)**2)
        gaps.append(gap)
    return np.array(weights), np.array(gaps), state_count


def main():
    started = time.perf_counter()
    results = []
    for N in (4, 6):
        for ell in range(N):
            weights, gaps, state_count = enumerated_spectrum(N, ell)
            for tau in (0, 0.25, 1, 4, 8, 16):
                exact = float(np.dot(weights, np.exp(-tau * gaps)))
                filtered = filtered_kernel(N, ell, tau)
                err = abs(filtered - exact)
                results.append({
                    "N": N, "ell": ell, "q": 2 * np.pi * ell / N,
                    "tau": tau, "state_count": state_count,
                    "complete_Bethe_kernel": exact,
                    "filtered_kernel_real": filtered.real,
                    "filtered_kernel_imag": filtered.imag,
                    "absolute_error": err,
                    "relative_error": err / exact if exact else None,
                })
    short = [item for item in results if item["tau"] <= 4]
    assert max(item["absolute_error"] for item in short) < 2e-10
    report = {
        "scope": "Tiny N4,N6 formula validation only; large-time conditioning unresolved, no susceptibility integral claimed",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "numpy": np.__version__, "rows": results,
        "max_error_tau_le_4": max(item["absolute_error"] for item in short),
        "max_error_all_tau": max(item["absolute_error"] for item in results),
        "max_relative_error_all_tau": max(item["relative_error"] for item in results),
        "seconds": time.perf_counter() - started,
    }
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
