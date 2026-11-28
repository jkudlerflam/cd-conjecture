"""High-precision full-Fock port coefficients plus independent sector checks."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import time
import mpmath as mp
import numpy as np
import scipy.linalg as la


def as_mp(x):
    return mp.matrix([[mp.mpf(a)+1j*mp.mpf(b) for a, b in zip(ar, br)]
                      for ar, br in zip(x['real'], x['imaginary'])])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = Path('contrib/unbounded_d9_numerics_20261128')
    start = time.monotonic()
    for point in ('resolvable', 'team_c'):
        for dps in (60, 80):
            subprocess.run([sys.executable, str(base/'solver/port2_mp.py'),
                            '--point', point, '--dps', str(dps), '--output',
                            str(args.output_dir/f'{point}_{dps}.json')], check=True)
    mp.mp.dps = 90
    spec = importlib.util.spec_from_file_location('precision_cluster',
        'contrib/markerless_uniform_matching_20261118/cluster.py')
    cluster = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cluster)
    report = dict(scope='Full-Fock finite-order coefficient and finite-sector diagnostics; no CFT claim.', comparisons={})
    for point in ('resolvable', 'team_c'):
        a = json.loads((args.output_dir/f'{point}_60.json').read_text())
        b = json.loads((args.output_dir/f'{point}_80.json').read_text())
        comparisons = {}
        for name in ('matrix_K2', 'quadratic', 'quartic', 'higher'):
            x, y = as_mp(a[name]), as_mp(b[name])
            absolute = max(abs(v) for v in x-y)
            scale = max(abs(v) for v in y)
            relative = absolute/max(scale, mp.mpf('1e-200'))
            comparisons[name] = dict(max_absolute=mp.nstr(absolute, 30), max_relative=mp.nstr(relative, 30))
            assert relative < mp.mpf('1e-35')
        p = {k: float(v) for k, v in b['parameters'].items() if k != 'n'}
        p.update(phiA=np.pi/4, phiB=0., psiA=np.pi, psiB=np.pi/2)
        c = cluster.Cluster(2, 2, p)
        direct = c.coefficients(field_scale=0.)['K2']
        exact = np.array(as_mp(b['matrix_K2']).tolist(), complex)
        difference = float(la.norm(direct-exact, 2))
        comparisons['literal_double_full_K2_difference'] = difference
        comparisons['literal_double_full_K2_relative_difference'] = difference/la.norm(exact, 2)
        assert difference < 1e-12
        report['comparisons'][point] = comparisons
    (args.output_dir/'precision_comparison.json').write_text(json.dumps(report, indent=2)+'\n')
    subprocess.run([sys.executable, str(base/'solver/effective_chain.py'), '--input',
                    str(args.output_dir/'resolvable_80.json'), '--output',
                    str(args.output_dir/'effective_chain.json'), '--cells', '3', '4', '5'], check=True)
    subprocess.run([sys.executable, str(base/'auditor/competitor_grounds.py'), '--output',
                    str(args.output_dir/'competitor_grounds.json'), '--lambdas', '.1,.05'], check=True)
    report['runtime_seconds'] = time.monotonic()-start
    (args.output_dir/'precision_comparison.json').write_text(json.dumps(report, indent=2)+'\n')
    print('PRECISION SUITE PASS', json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
