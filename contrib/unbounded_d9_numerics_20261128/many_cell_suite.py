"""Bounded literal n=2 three-cell comparison and prior-source compatibility."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = Path('contrib/unbounded_d9_numerics_20261128')
    started = time.monotonic()
    commands = [
        ('fixed_roots', [str(base/'validate_fixed_roots.py'),
                         '--output', str(args.output_dir/'fixed_roots.json')]),
        ('independent_open', [str(base/'auditor/independent_audit.py'), '--n', '2',
                              '--cells', '2', '--parameters',
                              str(base/'auditor/ring_parameters.json'), '--chi', '2.5e-9',
                              '--lambdas', '.1', '--output',
                              str(args.output_dir/'resolvable_open_audit.json')]),
        ('literal_M3', [str(base/'literal/finite_cluster.py'), '--config',
                        str(base/'literal/ring_three_cell.json'), '--output',
                        str(args.output_dir/'ring_three_cell.json')]),
        ('M3_matching', [str(base/'literal/compare_three_cell.py'), '--literal',
                         str(args.output_dir/'ring_three_cell.json'), '--effective',
                         str(base/'data/precision/effective_chain.json'), '--coefficient',
                         str(base/'data/precision/resolvable_80.json'), '--output',
                         str(args.output_dir/'three_cell_comparison.json')]),
    ]
    timing = {}
    for name, command in commands:
        t0 = time.monotonic()
        subprocess.run([sys.executable, *command], check=True)
        timing[name] = time.monotonic()-t0
        print(name, 'complete', timing[name], flush=True)
        (args.output_dir/'suite_timing.json').write_text(json.dumps(timing, indent=2)+'\n')
    print('MANY CELL SUITE COMPLETE', time.monotonic()-started, flush=True)


if __name__ == '__main__':
    main()
