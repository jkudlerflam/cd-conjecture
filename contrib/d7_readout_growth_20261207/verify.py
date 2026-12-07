"""Replay the root, stability and rank certificates and check the IAS archive."""

import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
RUN = HERE / "data/d7wr-dec07-six-2130"
POINTS = (
    "points/reciprocal_first.json",
    "points/six_chiral.json",
    "continuation/seven_reciprocal.json",
    "continuation/seven_chiral.json",
)


def read(path):
    return json.loads(path.read_text())


def check_archive():
    record = read(RUN / "verified.json")
    snapshot = RUN / "snapshot.tar.gz"
    raw = RUN / "results/trace6.json"
    assert sha256(snapshot.read_bytes()).hexdigest() == record["snapshot_sha256"]
    assert sha256(raw.read_bytes()).hexdigest() == record["raw_output_sha256"]
    manifest = read(RUN / "manifest.json")
    with tarfile.open(snapshot, "r:gz") as archive:
        assert json.load(archive.extractfile("manifest.json")) == manifest
        assert set(manifest["files"]) == set(record["source_sha256"])
        for path, expected in record["source_sha256"].items():
            data = archive.extractfile("src/" + path).read()
            assert sha256(data).hexdigest() == expected, path
    with (RUN / "accounting.psv").open() as handle:
        allocation, = csv.DictReader(handle, delimiter="|")
    assert allocation == record["allocation"]
    assert (allocation["State"], allocation["ExitCode"]) == ("COMPLETED", "0:0")
    print(f"Verified the source archive, raw output and Slurm allocation {allocation['JobIDRaw']}")


def check_six_fit():
    from flint import ctx
    from chiral_fit import nominate
    from fit6 import NodeFit, node_set

    bracket = read(RUN / "results/trace6.json")["candidate_brackets"][5]
    ctx.prec = 448
    fit = NodeFit(node_set("cheb6")).solve(bracket["guess_mass"], bracket["guess_physical"])
    assert fit["input"] == read(HERE / POINTS[0])
    ctx.prec = 512
    point = nominate(fit["input"], "generic")["input"]
    for key in ("mass", "mu", "eta", "zeta"):
        point[key] = format(Decimal(point[key]), ".18f")
    for key in ("kappaL", "kappaR"):
        point[key][0] = format(Decimal(point[key][0]), ".18f")
    assert point == read(HERE / POINTS[1])
    print("Reconstructed the reciprocal and 18-decimal chiral six-bit inputs from IAS bracket 5")


def certificates():
    for point in POINTS:
        name = Path(point).name
        yield f"audit/{name}", ["audit/certify_point.py", point]
        if point.startswith("points/"):
            yield f"audit/rational_{name}", ["audit/rational_six.py", point]
        else:
            yield f"audit/residual_{name}", ["audit/seven_residual.py", point]
    yield "audit/stability.json", ["audit/stability.py", POINTS[1], "audit/rational_six_chiral.json"]
    yield "audit/stability_seven.json", ["audit/stability.py", POINTS[3], "audit/seven_chiral.json"]
    yield "audit/full_fock.json", ["audit/physical_wr1.py"]
    yield "audit/local_node_check.json", ["audit/local_node_check.py"]
    yield "audit/seven_leaf_check.json", ["audit/seven_leaf_check.py"]
    for name, radius in (("low", ".0001"), ("high", ".000001")):
        point = "input_n6_chiral.json" if name == "low" else "input_n6_high_mass.json"
        yield f"audit/anchor_{name}.json", [
            "audit/harmonic_box.py", f"../d7_larger_n_20261129/audit/{point}", "--radius", radius,
        ]
    for name, radius in (("local_nodes_wide.json", "1e-22"), ("local_nodes.json", "1e-37")):
        yield name, ["local_nodes.py", POINTS[2], "--radius", radius, "--output", "{file}"]
    yield "continuation/exclude_seven.json", ["continuation/exclude_seven.py", "--output", "{file}"]
    yield "continuation/round_six.json", ["continuation/round_six.py", "--output", "{file}"]


def check_certificates():
    with TemporaryDirectory() as directory:
        for expected, command in certificates():
            dest = Path(directory) / expected.replace("/", "_")
            writes_file = "{file}" in command
            args = [str(dest) if arg == "{file}" else arg for arg in command]
            output = subprocess.check_output([sys.executable, *args], cwd=HERE)
            result = dest.read_bytes() if writes_file else output
            frozen = (HERE / expected).read_bytes()
            if expected in ("continuation/exclude_seven.json", "continuation/round_six.json"):
                actual, saved = json.loads(result), json.loads(frozen)
                # These two searches record wall time alongside their interval output.
                actual.pop("elapsed_seconds")
                saved.pop("elapsed_seconds")
                assert actual == saved, expected
            elif result != frozen:
                raise ValueError(f"Replay differs from {expected}")
            print(f"Reproduced {expected}")


def check_costs():
    from flint import ctx
    from physical_costs import compute

    ctx.prec = 640
    assert [compute(POINTS[1]), compute(POINTS[3])] == read(HERE / "physical_costs.json")
    print("Reproduced the two selector, coefficient-spread and WR1-deletion checks")


if __name__ == "__main__":
    check_archive()
    check_six_fit()
    check_certificates()
    check_costs()
