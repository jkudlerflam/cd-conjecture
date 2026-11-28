"""Bounded IAS reproduction of existing modified-d=9 literal checks."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time

BASE = Path(__file__).resolve().parents[1]


def load(name, folder):
    path = BASE / folder / 'checks.py'
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    alln = load('pilot_alln_checks', 'markerless_all_n_20261118')
    uniform = load('pilot_uniform_checks', 'markerless_uniform_matching_20261118')
    report = dict(scope='reproduction of prior literal invariant-sector and coefficient checks; no CFT claim',
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  checks={})
    for name, function in [
        ('literal_and_grammar', alln.literal_and_grammar),
        ('two_cell_coefficient', alln.two_cell_coefficient),
        ('conversion_quartic', uniform.conversion),
        ('field_distortion', uniform.field_distortion),
        ('finite_lambda_n1', uniform.exact_low_cluster),
        ('frozen_sector_selection', uniform.frozen_sectors),
    ]:
        before = time.monotonic()
        report['checks'][name] = function()
        report['elapsed_seconds'] = time.monotonic() - start
        out.write_text(json.dumps(report, indent=2) + '\n')
        print(name, 'PASS', 'seconds', time.monotonic() - before, flush=True)
    print('ALL PASS', 'seconds', time.monotonic() - start, flush=True)


if __name__ == '__main__':
    main()
