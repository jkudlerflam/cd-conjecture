"""Rebuild the physical vertices, validated and independent flows, and Fermi sea."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent


def main(directory):
    directory.mkdir(parents=True, exist_ok=True)
    forward_path = directory / "forward.json"
    jobs = [
        ("forward", "vertices/forward.py", []),
        ("escape", "flow/certify_escape.py", [forward_path]),
        ("flow", "flow/one_loop.py", [forward_path, "--meshes", ".02", ".01", ".005", ".0025"]),
        ("current_audit", "auditor/current_audit.py", ["--compare", forward_path]),
        ("cone_audit", "auditor/cone_audit.py", ["--certificate", directory/"escape.json"]),
        ("filling", "filling.py", []),
        ("linear_cutoff", "linear_cutoff.py", []),
    ]
    records, outputs = {}, {}
    for name, source, args in jobs:
        dest = directory / (name+".json")
        started = perf_counter()
        subprocess.run([sys.executable, HERE/source, *args, "--output", dest], check=True, stdout=subprocess.DEVNULL)
        outputs[name] = json.loads(dest.read_text())
        records[name] = dict(seconds=perf_counter()-started, sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
        print(name, records[name], flush=True)

    bounds = outputs["escape"]["records"]
    lower = max(map(Fraction, bounds))
    upper = min(Fraction(b["pole_time_at_most"]) for b in bounds.values() if "pole_time_at_most" in b)
    assert bounds["79/128"]["P24_cone"]["entered"] and Fraction(bounds["1/4"]["U"][0]) > 0
    assert outputs["cone_audit"]["verified_entry_time"] == "79/128"
    assert Fraction(".6201768517") < lower < upper < Fraction(".6201768577")
    trajectories = outputs["current_audit"]["trajectories"]
    poles = [t["samples"][-1]["s"]/10 for t in trajectories]
    assert all(float(lower) < p < float(upper) for p in poles)
    assert abs(poles[-1]-poles[0]) < 1e-10
    assert abs(outputs["flow"]["convergence"][-1]["times"]["100000000"] - poles[-1]) < 6e-9
    assert max(t["direct_wedge_discrepancy"] for t in outputs["filling"]["quadrature_checks"]) < 1e-14
    assert abs(outputs["filling"]["fixed_filling_thermodynamic_chemical_potential_shift_per_g2_tau"] + .00437015133) < 1e-12
    assert outputs["linear_cutoff"]["repeat_binary_outputs_equal"]
    checks = dict(pole_interval_s_exact=[str(lower),str(upper)], tensor_pole_s=poles,
                  full_tensor_tolerance_difference_s=abs(poles[-1]-poles[0]), all_checks_pass=True,
                  records=records)
    (directory/"verification.json").write_text(json.dumps(checks, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    main(parser.parse_args().output_dir.resolve())
