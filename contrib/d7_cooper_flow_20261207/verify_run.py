"""Verify a fetched Typhon run against its snapshot, local inputs and numerical checks."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import tarfile


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(run):
    manifest = json.loads((run/"manifest.json").read_text())
    job_id = (run/"job-id").read_text().strip()
    with (run/"accounting.psv").open() as fp:
        row, = csv.DictReader(fp, delimiter="|")
    assert row["JobIDRaw"] == job_id and row["State"] == "COMPLETED" and row["ExitCode"] == "0:0"
    assert (row["AllocCPUS"], row["ReqMem"], row["Timelimit"]) == ("1", "2G", "00:05:00")
    runtime = json.loads((run/"logs/runtime.json").read_text())
    assert runtime["node"].split(".")[0] == row["NodeList"] and runtime["job_id"] == job_id
    assert not (run/"logs"/(job_id+".err")).read_bytes()
    checksum = digest(run/"snapshot.tar.gz")
    assert checksum == (run/"snapshot.sha256").read_text().split()[0]
    sources = {}
    with tarfile.open(run/"snapshot.tar.gz") as archive:
        assert archive.extractfile("manifest.json").read() == (run/"manifest.json").read_bytes()
        for helper in ["batch.sh", "environment.sh"]:
            assert archive.extractfile(helper).read() == (REPO/"tools/typhon"/helper).read_bytes()
        for name in manifest["files"]:
            actual = hashlib.sha256(archive.extractfile("src/"+name).read()).hexdigest()
            assert actual == digest(REPO/name), name
            sources[name] = actual
    result = run/"results"
    findings = json.loads((result/"verification.json").read_text())
    assert findings["all_checks_pass"] and len(findings["records"]) == 7
    for name, info in findings["records"].items():
        assert digest(result/(name+".json")) == info["sha256"]
    equal = {"forward":"vertices/forward.json", "escape":"flow/escape.json",
             "flow":"flow/flow.json", "linear_cutoff":"linear_cutoff.json"}
    for name, local in equal.items():
        assert digest(result/(name+".json")) == digest(HERE/local)
    local_audit = json.loads((HERE/"auditor/current_audit.json").read_text())
    remote_audit = json.loads((result/"current_audit.json").read_text())
    slope_error = max(abs(a-b) for a,b in zip(local_audit["cell_slopes"], remote_audit["cell_slopes"]))
    assert slope_error < 1e-28
    pole_error = max(abs(a["samples"][-1]["s"] - b["samples"][-1]["s"])/10
                     for a,b in zip(local_audit["trajectories"], remote_audit["trajectories"]))
    assert pole_error < 1e-10
    local_cone = json.loads((HERE/"auditor/cone_audit.json").read_text())
    remote_cone = json.loads((result/"cone_audit.json").read_text())
    assert remote_cone["walls"] == local_cone["walls"]
    assert remote_cone["rigorous_entry_from_25_coordinate_enclosure"] == local_cone["rigorous_entry_from_25_coordinate_enclosure"]
    local_fill = json.loads((HERE/"filling.json").read_text())
    remote_fill = json.loads((result/"filling.json").read_text())
    sea_error = max(abs(a-b) for a,b in zip(local_fill["total_self_energy_per_g2_tau"], remote_fill["total_self_energy_per_g2_tau"]))
    assert sea_error < 1e-15
    assert remote_fill["quadrature_checks"][-1]["change_from_previous_order"] < 1e-16
    assert max(t["direct_wedge_discrepancy"] for t in remote_fill["quadrature_checks"]) < 1e-16
    compare = remote_audit["peer_comparison_after_independent_flow"]
    assert compare["reference_sha256"] == digest(result/"forward.json")
    return dict(slurm=job_id, node=row["NodeList"], state=row["State"], elapsed=row["Elapsed"],
                snapshot_sha256=checksum, matched_snapshot_sources=sources,
                equal_local_and_IAS_results=list(equal), independent_pole_s_cross_platform_difference=pole_error,
                cell_slope_cross_platform_error=slope_error, total_self_energy_cross_platform_error=sea_error,
                independent_tensor_to_rational_centres=compare["max_absolute_deviation_from_enclosure_centres"],
                all_checks_pass=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("--record", type=Path)
    args = ap.parse_args()
    data = json.dumps(check(args.run), indent=2, allow_nan=False) + "\n"
    if args.record:
        args.record.write_text(data)
    else:
        print(data, end="")
