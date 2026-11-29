"""Verify every retained Slurm allocation, exact input snapshot and raw result."""
import csv
import hashlib
import json
from pathlib import Path
import tarfile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(directory):
    manifest = json.loads((directory/"manifest.json").read_text())
    hashes = json.loads((directory/"sha256.json").read_text())
    allocation, = csv.DictReader((directory/"accounting.psv").read_text().splitlines(),delimiter="|")
    assert (allocation["State"],allocation["ExitCode"]) == ("COMPLETED","0:0")
    assert (allocation["AllocCPUS"],allocation["ReqMem"],allocation["Timelimit"]) == ("1","2G","00:05:00")
    assert (allocation["Partition"],allocation["Account"],allocation["QOS"]) == ("typhon","physics","short")
    assert allocation["JobName"] == "cd-"+manifest["run"]
    assert (directory/(allocation["JobIDRaw"]+".err")).stat().st_size == 0
    archive = directory/"snapshot.tar.gz"
    assert digest(archive.read_bytes()) == hashes["archive"] == (directory/"snapshot.sha256").read_text().split()[0]
    with tarfile.open(archive) as saved:
        assert json.load(saved.extractfile("manifest.json")) == manifest
        assert set(manifest["files"]) == set(hashes["snapshot_source"])
        for name,expected in hashes["snapshot_source"].items():
            assert digest(saved.extractfile("src/"+name).read()) == expected, name
    for name,expected in hashes["result_files"].items():
        assert digest((directory/name).read_bytes()) == expected, name
    return allocation["JobIDRaw"], allocation["Elapsed"]


if __name__ == "__main__":
    data = Path(__file__).parent/"data"
    checked = [check(folder) for folder in sorted(data.iterdir()) if folder.is_dir()]
    assert len(checked) == len(set(x[0] for x in checked)) == 11
    print("Verified eleven allocations, source snapshots and result files",sorted(checked))
