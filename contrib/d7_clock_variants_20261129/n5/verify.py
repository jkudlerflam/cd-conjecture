"""Replay the four finite WR1 certificates, perturbation guards and IAS archives."""

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import tarfile
import tempfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = {
    "first": "projective/input_n5_first.json",
    "refine_pilot": "search/input_n5_refine_pilot.json",
    "rounded": "projective/input_n5_rounded.json",
    "rounded12": "conditioning/input_n5_rounded12.json",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run(script, *arguments):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    return subprocess.run([sys.executable, HERE / script, *arguments],
                          check=True, capture_output=True, env=env).stdout


def check_file(script, arguments, reference, scratch):
    output = scratch / Path(reference).name
    run(script, *arguments, "--output", output)
    actual = output.read_bytes()
    assert actual == (HERE / reference).read_bytes(), reference
    return digest(actual)


def check_archive(directory):
    rec = json.loads((directory / "verified.json").read_text())
    archive = directory / "snapshot.tar.gz"
    checksum = digest(archive.read_bytes())
    assert checksum == rec["snapshot_sha256"] == (directory / "snapshot.sha256").read_text().split()[0]
    with tarfile.open(archive) as tar:
        manifest = json.load(tar.extractfile("manifest.json"))
        assert manifest == json.loads((directory / "manifest.json").read_text())
        assert set(manifest["files"]) == set(rec["source_sha256"])
        for name, expected in rec["source_sha256"].items():
            assert digest(tar.extractfile("src/" + name).read()) == expected, name
    for name, expected in rec["result_sha256"].items():
        assert digest((directory / "results" / name).read_bytes()) == expected, name
    accounting = rec["accounting"]
    assert accounting["State"] == "COMPLETED" and accounting["ExitCode"] == "0:0"
    return dict(job=accounting["JobIDRaw"], state=accounting["State"], exit=accounting["ExitCode"],
                archive_sha256=checksum, sources=len(manifest["files"]),
                results_sha256=rec["result_sha256"])


def replay(scratch):
    checks = {}
    certify, guards = "audit/certify_wr1.py", "audit/guards_wr1.py"
    hashes = {"calibration": check_file(certify, ["--calibrate"], "audit/calibration.json", scratch)}
    for name, source in CASES.items():
        physical = HERE / source
        cert = f"audit/certificate_{name}.json"
        hashes[cert] = check_file(certify, [physical], cert, scratch)
        guard = f"audit/guards_{name}.json"
        hashes[guard] = check_file(guards, [physical, HERE / cert], guard, scratch)
        point = json.loads((HERE / cert).read_text())
        assert point["simple_real_momenta"] == 10 and point["unordered_pairs"] == 55
        checks[name] = dict(physical_input_sha256=digest(physical.read_bytes()),
                            roots=point["simple_real_momenta"], pairs=point["unordered_pairs"],
                            minimum_abs_slope_lower=point["minimum_abs_physical_slope_lower_decimal"],
                            pair_chord_lower=point["pair_product_chord"]["lower_decimal"])
    for name, g in (("first", "1/8"), ("rounded", "1/16"), ("rounded12", "1/8")):
        ref = f"projective/selection_{name}.json"
        hashes[ref] = check_file("bond_wr1.py", [HERE / CASES[name], "--g", g, "--lam", "1/512"], ref, scratch)
        witness = json.loads((HERE / ref).read_text())
        assert Fraction(witness["rational_selection_bounds"]["selector_margin_lower"]) > Fraction(".0065085")
    for module in ("conditioning/fixed_nodes", "conditioning/rounding"):
        ref = module + ".json"
        fresh = run(module + ".py")
        assert json.loads(fresh) == json.loads((HERE / ref).read_bytes()), ref
        hashes[ref] = digest((HERE / ref).read_bytes())
    for script, ref in (("audit/zeta_slice.py", "audit/zeta_slice.json"),
                        ("audit/check_conditioning.py", "audit/conditioning_checks.json")):
        before = (HERE / ref).read_bytes()
        run(script)
        assert (HERE / ref).read_bytes() == before, ref
        hashes[ref] = digest(before)
    runs = {path.name: check_archive(path) for path in sorted((HERE / "data").iterdir())}
    return dict(scope="Finite n=5 leading coefficient and physical sector selection at named inputs",
                python=platform.python_version(), rechecked_cases=checks, matched_artifacts=hashes,
                archived_allocations=runs, status="All checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    target = parser.parse_args().output
    with tempfile.TemporaryDirectory() as scratch:
        result = replay(Path(scratch))
    encoded = json.dumps(result, indent=2) + "\n"
    if target is None:
        print(encoded, end="")
    else:
        target.write_text(encoded)
