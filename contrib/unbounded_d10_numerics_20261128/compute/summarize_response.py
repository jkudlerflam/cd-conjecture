"""Small JSON-only response postprocessor; no many-body computation.

The residual estimates use an analytic, volume-dependent gap lower bound.
Floating residuals are not outward-rounded interval certificates.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math


def finite_gap_lower_bound(N):
    """Even N=V only; derivation and independent audit in README.md."""
    if N < 2 or N % 2:
        raise ValueError("gap bound here assumes even N=V")
    L = 2 * N
    return min(4 * math.sin(math.pi / L),
               4 * math.sin(math.pi / (N * L))**2 / math.sin(math.pi / L))


def summarize(path):
    path = Path(path)
    result = json.loads(path.read_text())
    if result["status"] != "completed":
        raise ValueError(f"Incomplete solver result: {path}")
    N, V = result["N"], result["V"]
    final = result["solves"][-1]
    obs = final["observables"]
    row = {
        "N": N, "V": V, "dimension": result["dimension"],
        "input_result": str(path),
        "input_result_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "solver_source_sha256": result["provenance"]["source_sha256"],
        "evidence_origin": "2026-11-28 IAS exact gap-space solve; preserved source snapshot",
        "slurm_job_id": result["provenance"].get("slurm_job_id"),
        "gamma_zero": obs["gamma_zero"],
        "smallest_nonzero_q": obs["smallest_nonzero_q"],
        "gamma_smallest_nonzero_q": obs["gamma_smallest_nonzero_q"],
        "gamma_pi": obs["gamma_pi"], "gamma_max": obs["gamma_max"],
        "local_T": obs["local_T"], "neighbor_M": obs["neighbor_M"],
        "gamma": obs["gamma"],
        "true_residual_norm": final["true_residual_norm"],
        "true_relative_residual": final["true_relative_residual"],
        "max_gamma_tolerance_change": final.get("max_gamma_change_from_previous"),
        "ground_residual_norm": result["ground"]["residual_norm"],
        "ground_alpha_max_error": result["ground"]["alpha_max_error"],
        "canonical_reference_error": result.get("canonical_zero_reference", {}).get("absolute_error"),
        "total_seconds": result["timings"]["total_seconds"],
        "peak_rss_bytes": result["peak_rss_bytes"],
        "period_10_compatible": result["period_10_compatible"],
    }
    if N == V and N % 2 == 0:
        delta = finite_gap_lower_bound(N)
        alpha = result["ground"]["alpha_analytic"]
        eta = final["true_residual_norm"]
        local_error = math.sqrt(alpha * (1 - alpha)) * eta / delta
        row["residual_diagnostic"] = {
            "analytic_finite_volume_gap_lower_bound": delta,
            "T_error_bound_from_floating_residual": local_error,
            "each_gamma_error_bound_from_floating_residual": N * local_error,
            "M_error_bound_from_floating_residual": 4 * local_error,
            "scope": "Exact-arithmetic residual inequality evaluated in floating arithmetic; not an interval certificate; ground/energy rounding separately reported",
        }
        row["hydrodynamic_diagnostic_T_plus_C_over_N"] = obs["hydrodynamic_diagnostic_T_plus_C_over_N"]
    return row


def legacy_rows(path, exclude_N):
    """Earlier saved finite responses; do not invent missing run diagnostics."""
    path = Path(path)
    saved = json.loads(path.read_text())
    rows = []
    for result in saved["gap_responses"]:
        N, V = result["N"], result["V"]
        if N in exclude_N:
            continue
        gamma = result["gamma"]
        alpha = result["alpha"]
        local_T = sum(gamma) / N
        rows.append({
            "N": N, "V": V, "dimension": result["dimension"],
            "input_result": str(path),
            "input_result_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "solver_source_sha256": None,
            "evidence_origin": "2026-11-18 saved gap response; original run source hash and tolerance comparison unavailable",
            "slurm_job_id": None,
            "gamma_zero": gamma[0], "smallest_nonzero_q": 2 * math.pi / N,
            "gamma_smallest_nonzero_q": gamma[1],
            "gamma_pi": gamma[N // 2], "gamma_max": max(gamma),
            "local_T": local_T,
            "neighbor_M": sum(4 * math.sin(math.pi * j / N)**2 * val for j, val in enumerate(gamma)) / N,
            "gamma": gamma,
            "true_residual_norm": result["residual"],
            "true_relative_residual": result["residual"] / math.sqrt(alpha * (1 - alpha)),
            "relative_residual_provenance": "derived from saved absolute residual and analytic contact variance",
            "max_gamma_tolerance_change": None,
            "ground_residual_norm": None, "ground_alpha_max_error": None,
            "canonical_reference_error": None, "total_seconds": None,
            "peak_rss_bytes": None, "period_10_compatible": N % 10 == 0,
            "hydrodynamic_diagnostic_T_plus_C_over_N": local_T + (2 / math.pi * (0.25 + 1 / math.pi**2)**2) / N,
        })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("results", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--markdown", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--prior", type=Path)
    args = parser.parse_args()
    rows = [summarize(path) for path in args.results]
    if args.prior:
        rows += legacy_rows(args.prior, {row["N"] for row in rows})
    rows.sort(key=lambda row: (row["N"], row["V"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
        "scope": "finite exact gap-bath response; no uniform bound, period-10 interpolation, thermodynamic selector or CFT inference",
        "postprocessor_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "rows": rows,
    }, indent=2, allow_nan=False) + "\n")
    if args.csv:
        fields = ["N", "V", "dimension", "gamma_zero", "smallest_nonzero_q",
                  "gamma_smallest_nonzero_q", "gamma_pi", "gamma_max", "local_T",
                  "neighbor_M", "true_residual_norm", "true_relative_residual",
                  "max_gamma_tolerance_change", "ground_residual_norm",
                  "canonical_reference_error", "total_seconds", "peak_rss_bytes",
                  "period_10_compatible", "evidence_origin", "slurm_job_id",
                  "input_result", "input_result_sha256", "solver_source_sha256"]
        with args.csv.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    lines = [
        "| N=V | D | gamma(0) | q1=2pi/N | gamma(q1) | gamma(pi) | T_N | M_N | true relative residual |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in rows:
        lines.append(f"| {row['N']} | {row['dimension']:,} | {row['gamma_zero']:.12g} | {row['smallest_nonzero_q']:.9g} | {row['gamma_smallest_nonzero_q']:.12g} | {row['gamma_pi']:.12g} | {row['local_T']:.12g} | {row['neighbor_M']:.12g} | {row['true_relative_residual']:.3g} |")
    table = "\n".join(lines) + "\n"
    if args.markdown:
        args.markdown.write_text(table)
    print(table, end="")


if __name__ == "__main__":
    main()
