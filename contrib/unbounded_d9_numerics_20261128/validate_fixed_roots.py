"""Verify the narrow prior-source endpoint correction against preserved roots."""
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
import mpmath as mp


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    base = Path('contrib/markerless_all_n_20261118').resolve()
    sys.path.insert(0, str(base))
    spec = importlib.util.spec_from_file_location('fixed_alln_checks', base/'checks.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    started = time.monotonic()
    result = module.high_precision_roots()
    saved = json.loads((base/'checks.json').read_text())['high_precision_roots']
    rows = []
    for old, new in zip(saved['checks'], result['checks']):
        delta = max(abs(mp.mpf(a)-mp.mpf(b)) for a, b in zip(old['roots'], new['roots']))
        assert delta < mp.mpf('1e-55')
        rows.append(dict(eta=new['eta'], maximum_printed_root_difference=str(delta),
                         saved_delta4=old['delta4'], new_delta4=new['delta4']))
    out = dict(scope='Narrow source reproducibility fix; historical numerical record and analytic proof unchanged.',
               mpmath_version=mp.__version__, passed=True, result=result,
               saved_comparison=rows, elapsed_seconds=time.monotonic()-started,
               sha256={name:hashlib.sha256((base/name).read_bytes()).hexdigest()
                       for name in ('checks.py', 'checks.json')})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2)+'\n')
    print('FIXED ROOT CHECK PASS', json.dumps(rows), flush=True)


if __name__ == '__main__':
    main()
