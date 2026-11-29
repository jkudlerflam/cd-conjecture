"""Verify retained IAS provenance and finite-reduction diagnostics.

Standard library only. This checks the actual source snapshots, allocation
and saved linear-algebra residuals; it does not turn floating results into
interval certificates or assert any finite-coupling/CFT conclusion.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import tarfile


BASE = Path(__file__).resolve().parent


def verify_archive(folder, expected_job):
    archive = folder / "snapshot.tar.gz"
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest == (folder / "snapshot.sha256").read_text().split()[0]
    expected_hashes = json.loads((folder / "source_hashes.json").read_text())
    manifest = json.loads((folder / "manifest.json").read_text())
    with tarfile.open(archive) as tar:
        actual = {
            member.name: hashlib.sha256(tar.extractfile(member).read()).hexdigest()
            for member in tar.getmembers() if member.isfile()
        }
        assert actual == expected_hashes
        assert json.load(tar.extractfile("manifest.json")) == manifest
    assert all("src/" + name in actual for name in manifest["files"])
    lines = (folder / "accounting.psv").read_text().splitlines()
    records = [dict(zip(lines[0].split("|"), line.split("|")))
               for line in lines[1:] if line]
    record = next(row for row in records if row["JobIDRaw"] == str(expected_job))
    assert record["State"] == "COMPLETED" and record["ExitCode"] == "0:0"
    assert record["AllocCPUS"] == "1" and record["ReqMem"] == "2G"
    assert (folder / "job-id").read_text().strip() == str(expected_job)
    assert (folder / f"{expected_job}.err").read_text() == ""
    return {"job": expected_job, "state": record["State"],
            "exit": record["ExitCode"], "snapshot_sha256": digest}


def verify_reduction(record, expected_d):
    local, reduction = record["local"], record["two_cell"]
    assert local["d"] == expected_d
    assert local["hermiticity_max"] == local["charge_commutator_max"] == 0
    assert local["forbidden_count_violations"] == 0 and not reduction["leaks"]
    assert reduction["code_count"] == 4 ** reduction["n"]
    assert reduction["code_orthogonality"] < 1e-13
    assert reduction["code_eigen_residual"] < 1e-13
    assert max(reduction["resolvent_solve_residuals"]) < 1e-14
    assert reduction["h0_bit_dependence"] < 1e-14
    assert max(reduction["odd_order_maxima"].values()) < 1e-14
    assert reduction["h2_gaussian_residual_over_T"] < 1e-8
    assert reduction["h4_full_fock_quartic_residual"] < 1e-14
    return {"d": expected_d, "n": reduction["n"],
            "gaussian_residual_over_hopping": reduction["h2_gaussian_residual_over_T"]}


def main():
    out = []
    for folder_name, job, result_name, d in (
        ("d8_pilot", 17797326, "full_fock8_n23.json", 8),
        ("d7_n3_pilot", 17797354, "full_fock7_n3.json", 7),
    ):
        folder = BASE / "data" / folder_name
        item = verify_archive(folder, job)
        records = json.loads((folder / result_name).read_text())
        item["reductions"] = [verify_reduction(record, d) for record in records]
        if d == 7:
            record = records[0]
            reduction = record["two_cell"]
            assert reduction["mu_over_T"] < 1e-12
            for control in record["physical_background_projection"].values():
                assert control["full_fock_residual"] < 1e-13
                assert control["leakage_count"] == 0
            reference = json.loads((BASE / "independent_audit/audit_n3_controls.json").read_text())
            hopping = reduction["T_divided_by_alpha4"]
            difference = max(abs(complex(hopping["real"][i][j], hopping["imag"][i][j])
                                 - float(Fraction(reference["T_exact"][i][j])))
                             for i in range(3) for j in range(3))
            assert difference < 1e-15
            item["independent_exact_T_max_difference"] = difference
        out.append(item)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
