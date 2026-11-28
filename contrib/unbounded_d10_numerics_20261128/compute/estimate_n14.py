"""Resource estimate from the measured N12 pilot; no many-body calculation."""
from pathlib import Path
import hashlib
import json
from math import comb

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "results/uc28-e-n12-20261128t2349/results/response.json"
pilot = json.loads(INPUT.read_text())
N = 14
D = comb(2 * N - 1, N)
nnz = 2 * N * comb(2 * N - 2, N - 1)
csr = 12 * nnz + 4 * (D + 1)
contacts, bars = N * D, (N - 1) * D
ratio_basis_work = N * D / (pilot["N"] * pilot["dimension"])
ratio_ground_work = N * N * D / (pilot["N"]**2 * pilot["dimension"])
ratio_edges = nnz / pilot["matrix"]["nnz"]
estimated_build = pilot["timings"]["build_seconds"] * ratio_basis_work
estimated_ground = pilot["timings"]["ground_seconds"] * ratio_ground_work
estimated_solves = sum(item["seconds"] for item in pilot["solves"]) * ratio_edges * N / pilot["N"]
out = {
    "scope": "Measured estimate only; no N14 result or submission implied",
    "pilot_result": str(INPUT.relative_to(HERE.parent.parent.parent)),
    "pilot_result_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
    "N": N, "V": N, "dimension": D, "nnz": nnz,
    "int32_CSR_safe": max(D, nnz) < 2**31,
    "csr_bytes": csr, "contact_bytes": contacts, "separator_bytes": bars,
    "one_float64_vector_bytes": 8 * D,
    "observed_peak_RSS_scaled_by_CSR_bytes": pilot["peak_rss_bytes"] * csr / pilot["matrix"]["csr_bytes"],
    "symmetry_materialized_upper_storage_bytes": 2 * csr + (24 * nnz + 4 * (D + 1)) + contacts + bars,
    "symmetry_upper_storage_explanation": "H and converted H.T plus a worst-case 2*nnz CSR subtraction capacity, contacts and separators; allocator/temporary workspace additional. The zero result normally does not touch this entire output allocation.",
    "build_estimate_seconds": estimated_build,
    "ground_estimate_seconds": estimated_ground,
    "CG_and_checkpoint_estimate_seconds": estimated_solves,
    "total_estimate_seconds": estimated_build + estimated_ground + estimated_solves,
    "timing_assumptions": "Build scales as N*D, ground product as N^2*D; matvec as nnz and iteration count as N. Small solve timings already include pilot checkpoint writes. Larger filesystem latency is not predictable.",
    "requested_resources": {"cpus-per-task": 1, "mem": "24G", "time": "00:10:00"},
    "checkpoint_policy": "latest CG vector every20 iterations and after each tolerance solve; retained outside results on IAS",
    "scientific_scope": "Non-period10-compatible free-bath convergence point; no period10 interpolation or uniform bound",
}
(HERE / "n14_estimate.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))
