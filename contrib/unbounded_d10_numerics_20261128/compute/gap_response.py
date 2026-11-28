"""Exact gap-bath contact response with compact combinatorial basis indexing.

Physical scope: the free vacancy bath of the corrected ORIGINAL d=10 mobile
model at zero port. This is neither a frozen-clock replacement nor an
interacting thermodynamic selector calculation. No nonzero-q Bethe truncation
is used. SciPy/numpy only; standard numerical thread counts are supplied by
the IAS allocation (and default to one outside it).
"""

from __future__ import annotations

import os

for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import argparse
from itertools import combinations
import hashlib
import json
from math import comb
from pathlib import Path
import platform
import resource
import signal
import sys
import time

import numpy as np
import scipy
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def peak_rss_bytes():
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(value if sys.platform == "darwin" else 1024 * value)


def analytic_energy(N, V):
    """Free phase-model ground energy, hopping t=1."""
    return -2.0 * np.sin(np.pi * V / (N + V)) / np.sin(np.pi / (N + V))


def analytic_alpha(N, V):
    if V == 0:
        return 1.0
    L = N + V
    return N / L - np.sin(np.pi * N / L)**2 / (N * L * np.sin(np.pi / L)**2)


def build_bath(N, V):
    """Build H and contacts without Python gap tuples or a state dictionary.

    Separators b_i=i+sum_{j<=i} g_j are lexicographically enumerated (N-1)
    subsets of {0,...,N+V-2}. Their zero-based rank is
      D-1-sum_i binom(N+V-2-b_i, N-1-i).
    An interior vacancy move j -> j-1 increments just b_{j-1}; its rank
    increment is binom(N+V-3-b_{j-1}, N-j-1). The wrap move subtracts one
    from every separator and is ranked directly. Each left move and its
    transpose are inserted, retaining the doubled periodic bond at N=2.
    """
    if N < 2 or V < 1:
        raise ValueError("This finite-response implementation requires N>=2, V>=1")
    M, K = N + V - 1, N - 1
    D = comb(M, K)
    directed_entries = 2 * N * comb(M - 1, K)
    if max(D, directed_entries) >= 2**31:
        raise ValueError("CSR int32 range exceeded; use a different scalable algorithm")
    if M >= 256:
        raise ValueError("Compact separator storage requires N+V-1<256")
    flat = np.fromiter((b for bars in combinations(range(M), K) for b in bars),
                       dtype=np.uint8, count=D * K)
    bars = flat.reshape(D, K)
    contacts = np.empty((D, N), dtype=bool)
    contacts[:, 0] = bars[:, 0] == 0
    contacts[:, -1] = bars[:, -1] == M - 1
    contacts[:, 1:-1] = np.diff(bars, axis=1) == 1
    degrees = 2 * np.count_nonzero(~contacts, axis=1)
    indptr = np.empty(D + 1, dtype=np.int32)
    indptr[0] = 0
    np.cumsum(degrees, out=indptr[1:])
    assert int(indptr[-1]) == directed_entries
    indices = np.empty(directed_entries, dtype=np.int32)
    cursor = indptr[:-1].copy()
    choose = np.zeros((M + 1, K + 1), dtype=np.int64)
    for a in range(M + 1):
        for b in range(min(a, K) + 1):
            choose[a, b] = comb(a, b)
    for j in range(N):
        rows = np.flatnonzero(~contacts[:, j]).astype(np.int32)
        if j:
            cols = rows + choose[M - 2 - bars[rows, j - 1].astype(np.int16),
                                 N - j - 1]
        else:
            cols = np.full(len(rows), D - 1, dtype=np.int64)
            for i in range(K):
                cols -= choose[M - bars[rows, i], K - i]
        assert cols.min() >= 0 and cols.max() < D
        indices[cursor[rows]] = cols
        cursor[rows] += 1
        indices[cursor[cols]] = rows
        cursor[cols] += 1
    assert np.array_equal(cursor, indptr[1:])
    H = sp.csr_matrix((-np.ones(directed_entries), indices, indptr), shape=(D, D))
    H.sum_duplicates()
    H.sort_indices()
    return H, contacts, bars


def analytic_ground(N, V, bars):
    """Positive normalized ground state from the complementary Fourier minor.

    The usual V-vacancy Bethe determinant is the Vandermonde on the V star
    positions. Jacobi's complementary-minor identity replaces those by the
    N positions (b_0,...,b_{N-2}, L-1). Its normalized magnitude is
      prod_{a<b} 2 sin(pi*(z_b-z_a)/L) / sqrt(N*L**(N-1)).
    The phase is configuration independent after taking the stoquastic
    positive convention. The norm and exact-energy residual are checked.
    """
    L = N + V
    omega = np.ones(len(bars))
    for i in range(N - 1):
        omega *= 2 * np.sin(np.pi * (L - 1 - bars[:, i]) / L)
        for j in range(i + 1, N - 1):
            omega *= 2 * np.sin(np.pi * (bars[:, j] - bars[:, i]) / L)
    omega /= np.sqrt(float(N) * float(L)**(N - 1))
    raw_norm = float(np.linalg.norm(omega))
    omega /= raw_norm
    return omega, raw_norm


def uniform_fermion_reference(N):
    """Exact canonical q=0 sum, independent of the gap-space linear solve.

    This two-particle-hole rule is used ONLY at q=0. It is invalid for the
    shifted Bethe grids of nonzero material momentum.
    """
    if N % 2:
        return None
    L = 2 * N
    k = 2 * np.pi * (np.arange(L) - L / 2 + 0.5) / L
    energy = -2 * np.cos(k)
    occupied, empty = np.flatnonzero(energy < 0), np.flatnonzero(energy > 0)
    empty_set = set(map(int, empty))
    value = 0.0
    for h1, h2 in combinations(occupied, 2):
        for p1 in empty:
            p2 = int((h1 + h2 - p1) % L)
            if p2 not in empty_set or p1 >= p2:
                continue
            amplitude = 2 / L * (np.cos(k[p1] - k[h1]) - np.cos(k[p1] - k[h2]))
            gap = energy[p1] + energy[p2] - energy[h1] - energy[h2]
            value += amplitude**2 / (N * gap)
    return float(value)


def observables(contacts, omega, y, alpha):
    weighted = omega * y
    col = np.array([np.dot(contacts[:, j], weighted) for j in range(contacts.shape[1])])
    col -= alpha * weighted.sum()
    spectrum = np.fft.fft(col)
    gam = spectrum.real
    N = len(gam)
    weights = 4 * np.sin(np.pi * np.arange(N) / N)**2
    return {
        "G_column": col.tolist(),
        "gamma": gam.tolist(),
        "gamma_zero": float(gam[0]),
        "smallest_nonzero_q": float(2 * np.pi / N),
        "gamma_smallest_nonzero_q": float(gam[1]),
        "gamma_pi": float(gam[N // 2]) if N % 2 == 0 else None,
        "gamma_max": float(gam.max()),
        "gamma_min": float(gam.min()),
        "local_T": float(col[0]),
        "mean_gamma_minus_T": float(gam.mean() - col[0]),
        "neighbor_M": float(np.dot(weights, gam) / N),
        "G_reflection_error": float(np.max(np.abs(col - col[(-np.arange(N)) % N]))),
        "gamma_imaginary_error": float(np.max(np.abs(spectrum.imag))),
    }


class StopRequested(RuntimeError):
    pass


def solve_response(case, output, checkpoint_dir, provenance):
    started = time.perf_counter()
    N, V = int(case["N"]), int(case.get("V", case["N"]))
    output = Path(output)
    checkpoint_dir = Path(checkpoint_dir)
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "status": "building",
        "scope": "exact free vacancy gap bath; original corrected d=10 model; t=1",
        "N": N, "V": V, "physical_L": N + V,
        "dimension": comb(N + V - 1, V),
        "period_10_compatible": N % 10 == 0,
        "normalization": "G_ij=<x_i,(H-E)^(-1)_perp x_j>, gamma=FFT(G_column); no factor two",
        "config": case, "provenance": provenance,
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "timings": {}, "solves": [],
    }
    save_json(output, report)
    print(json.dumps({"phase": "building", "N": N, "V": V, "dimension": report["dimension"]}), flush=True)
    H, contacts, bars = build_bath(N, V)
    report["timings"]["build_seconds"] = time.perf_counter() - started
    report["matrix"] = {
        "nnz": H.nnz,
        "csr_bytes": H.data.nbytes + H.indices.nbytes + H.indptr.nbytes,
        "contacts_bytes": contacts.nbytes,
        "separator_bytes": bars.nbytes,
        "index_dtype": str(H.indices.dtype),
        "asymmetry_nnz": (H - H.T).nnz,
    }
    assert report["matrix"]["asymmetry_nnz"] == 0
    stage = time.perf_counter()
    omega, raw_norm = analytic_ground(N, V, bars)
    del bars
    E0, alpha = analytic_energy(N, V), analytic_alpha(N, V)
    energy_residual = H @ omega - E0 * omega
    contacts_mean = np.array([np.dot(omega * omega, contacts[:, j]) for j in range(N)])
    report["ground"] = {
        "analytic_energy": float(E0), "rayleigh_energy": float(np.dot(omega, H @ omega)),
        "raw_norm": raw_norm, "normalized_norm": float(np.linalg.norm(omega)),
        "residual_norm": float(np.linalg.norm(energy_residual)),
        "residual_max": float(np.max(np.abs(energy_residual))),
        "alpha_analytic": float(alpha), "alpha_expectations": contacts_mean.tolist(),
        "alpha_max_error": float(np.max(np.abs(contacts_mean - alpha))),
        "alpha_spread": float(np.ptp(contacts_mean)),
        "minimum_amplitude": float(omega.min()),
    }
    del energy_residual
    report["timings"]["ground_seconds"] = time.perf_counter() - stage
    assert abs(raw_norm - 1) < 2e-10
    assert report["ground"]["residual_norm"] < 2e-10
    assert report["ground"]["alpha_max_error"] < 2e-11
    rhs = (contacts[:, 0].astype(float) - alpha) * omega
    rhs_ground_overlap = float(np.dot(rhs, omega))
    rhs -= rhs_ground_overlap * omega
    rhsnorm = float(np.linalg.norm(rhs))
    op = sla.LinearOperator(H.shape, matvec=lambda x: H @ x - E0 * x + omega * np.dot(omega, x), dtype=float)
    report["rhs"] = {"norm": rhsnorm, "removed_ground_overlap": rhs_ground_overlap}
    report["status"] = "solving"
    report["peak_rss_bytes"] = peak_rss_bytes()
    save_json(output, report)
    print(json.dumps({"phase": "ground_ready", "N": N, "timings": report["timings"], "ground_residual": report["ground"]["residual_norm"], "peak_rss_bytes": report["peak_rss_bytes"]}), flush=True)
    stopped = [False]
    previous_handlers = {}
    for sig in (signal.SIGTERM, signal.SIGINT):
        previous_handlers[sig] = signal.signal(sig, lambda signum, frame: stopped.__setitem__(0, True))
    x0 = None
    checkpoint_npy = checkpoint_dir / "cg_latest.npy"
    checkpoint_meta = checkpoint_dir / "cg_latest.json"
    signature = {"N": N, "V": V, "source_sha256": provenance["source_sha256"]}
    if case.get("resume", True) and checkpoint_meta.exists() and checkpoint_npy.exists():
        saved = json.loads(checkpoint_meta.read_text())
        if saved.get("signature") == signature:
            x0 = np.load(checkpoint_npy)
            if x0.shape != (H.shape[0],):
                raise ValueError("Checkpoint dimension mismatch")
    previous_observables = None
    checkpoint_every = int(case.get("checkpoint_every_iterations", 20))
    try:
        for rtol in case.get("rtols", [1e-9, 1e-12]):
            stage = time.perf_counter()
            iterations = [0]
            def checkpoint(x, final=False):
                temporary = checkpoint_dir / "cg_latest.tmp.npy"
                np.save(temporary, x)
                temporary.replace(checkpoint_npy)
                save_json(checkpoint_meta, {"signature": signature, "rtol": rtol, "iterations": iterations[0], "final": final})
            def callback(x):
                iterations[0] += 1
                if iterations[0] % checkpoint_every == 0 or stopped[0]:
                    checkpoint(x)
                    print(json.dumps({"phase": "cg", "N": N, "rtol": rtol, "iterations": iterations[0], "seconds": time.perf_counter() - stage}), flush=True)
                if stopped[0]:
                    raise StopRequested("signal requested a checkpoint and stop")
            y, info = sla.cg(op, rhs, x0=x0, rtol=float(rtol), atol=0.0,
                             maxiter=int(case.get("maxiter", 3000)), callback=callback)
            checkpoint(y, final=True)
            residual = op @ y - rhs
            obs = observables(contacts, omega, y, alpha)
            if N == V:
                hydro_C = 2 / np.pi * (0.25 + 1 / np.pi**2)**2
                obs["hydrodynamic_diagnostic_T_plus_C_over_N"] = float(obs["local_T"] + hydro_C / N)
            solve = {
                "rtol": rtol, "info": int(info), "iterations": iterations[0],
                "seconds": time.perf_counter() - stage,
                "true_residual_norm": float(np.linalg.norm(residual)),
                "true_relative_residual": float(np.linalg.norm(residual) / rhsnorm),
                "solution_ground_overlap": float(np.dot(y, omega)),
                "observables": obs,
            }
            if previous_observables is not None:
                solve["max_gamma_change_from_previous"] = float(np.max(np.abs(np.array(obs["gamma"]) - previous_observables["gamma"])))
                solve["T_change_from_previous"] = float(obs["local_T"] - previous_observables["local_T"])
            report["solves"].append(solve)
            report["peak_rss_bytes"] = peak_rss_bytes()
            save_json(output, report)
            print(json.dumps({"phase": "cg_complete", "N": N, **{k: solve[k] for k in ("rtol", "info", "iterations", "seconds", "true_relative_residual")}, "local_T": obs["local_T"], "gamma_max": obs["gamma_max"]}), flush=True)
            if info != 0:
                raise RuntimeError(f"CG failed to converge: info={info}")
            if solve["true_relative_residual"] > max(5 * float(rtol), 5e-14):
                raise RuntimeError("True residual exceeds tolerance budget")
            if obs["gamma_min"] < -1e-10 or obs["G_reflection_error"] > 1e-9:
                raise RuntimeError("Contact positivity/reflection check failed")
            previous_observables = obs
            x0 = y
        if N == V and N % 2 == 0:
            reference = uniform_fermion_reference(N)
            error = abs(report["solves"][-1]["observables"]["gamma_zero"] - reference)
            report["canonical_zero_reference"] = {"gamma": reference, "absolute_error": error}
            if error > 2e-10:
                raise RuntimeError("Independent canonical zero-mode sum disagrees")
        report["status"] = "completed"
    except BaseException as exc:
        report["status"] = "stopped" if isinstance(exc, StopRequested) else "failed"
        report["exception"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        for sig, handler in previous_handlers.items():
            signal.signal(sig, handler)
        report["timings"]["total_seconds"] = time.perf_counter() - started
        report["peak_rss_bytes"] = peak_rss_bytes()
        save_json(output, report)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--checkpoint-dir", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.config.read_text())
    provenance = {
        "source": Path(__file__).name, "source_sha256": digest(__file__),
        "input": str(args.config), "input_sha256": digest(args.config),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "slurm_cpus_per_task": os.environ.get("SLURM_CPUS_PER_TASK"),
        "hostname": platform.node(),
        "thread_environment": {key: os.environ.get(key) for key in
                               ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")},
    }
    result = solve_response(case, args.output, args.checkpoint_dir, provenance)
    print(json.dumps({"status": result["status"], "output": str(args.output), "total_seconds": result["timings"]["total_seconds"], "peak_rss_bytes": result["peak_rss_bytes"]}), flush=True)


if __name__ == "__main__":
    main()
