"""Run two finite-coupling comparisons and their independent literal audit."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import numpy as np


def matrix(x):
    return np.array(x['real'])+1j*np.array(x['imaginary'])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = Path('contrib/unbounded_d9_numerics_20261128')
    commands = [
        ('open_author', [str(base/'literal/finite_cluster.py'), '--config',
                         str(base/'literal/two_cell.json')]),
        ('ring_author', [str(base/'literal/finite_cluster.py'), '--config',
                         str(base/'literal/ring_two_cell.json')]),
        ('open_audit', [str(base/'auditor/independent_audit.py'), '--n', '2',
                        '--chi', '.2', '--compare',
                        'contrib/markerless_uniform_matching_20261118/cluster.py']),
        ('ring_audit', [str(base/'auditor/independent_audit.py'), '--n', '2',
                        '--cells', '2', '--ring', '--parameters',
                        str(base/'auditor/ring_parameters.json'), '--chi', '2.5e-9',
                        '--lambdas', '.1,.05']),
        ('wrong_author', [str(base/'literal/finite_cluster.py'), '--config',
                          str(base/'literal/ring_wrong_length_n1_m3.json')]),
        ('wrong_audit', [str(base/'auditor/independent_audit.py'), '--n', '1',
                         '--cells', '3', '--ring', '--parameters',
                         str(base/'auditor/wrong_length_parameters.json'), '--chi', '2.5e-9',
                         '--lambdas', '.1,.05']),
    ]
    started = time.monotonic()
    timing = {}
    for name, command in commands:
        t0 = time.monotonic()
        subprocess.run([sys.executable, *command, '--output',
                        str(args.output_dir/(name+'.json'))], check=True)
        timing[name] = time.monotonic()-t0
        print(name, 'complete', timing[name], flush=True)
    reports = {}
    for kind in ('open', 'ring', 'wrong'):
        author = json.loads((args.output_dir/(kind+'_author.json')).read_text())
        audit = json.loads((args.output_dir/(kind+'_audit.json')).read_text())['cluster']
        comparisons = {}
        for name in (('K2', 'K4') if 'coefficients' in author else ()):
            comparisons[name+'_operator_difference'] = float(np.linalg.norm(
                matrix(author['coefficients'][name])-matrix(audit[name]), 2))
            assert comparisons[name+'_operator_difference'] < 1e-11
        rows = []
        for a, b in zip(author['rows'], audit['rows']):
            assert a['lam'] == b['lam']
            spectral = float(np.max(abs(np.array(a['energies'])-np.array(b['low_energies']))))
            polar = float(np.linalg.norm(matrix(a['exact_polar_frame'])-matrix(b['exact_effective']), 2))
            residual = max(a['max_eigenpair_residual'], b['eigensolver_residual_max'])
            assert spectral < 1e-11 and polar < 1e-11
            rows.append(dict(lam=a['lam'], spectral_max_difference=spectral,
                             full_Fock_polar_operator_difference=polar,
                             maximum_eigenpair_residual=residual,
                             author_fourth_order_error=a.get('fourth_order_error'),
                             audit_fourth_order_error=b['error_fourth']))
        reports[kind] = dict(**comparisons, rows=rows)
    selected = json.loads((args.output_dir/'ring_author.json').read_text())
    wrong = json.loads((args.output_dir/'wrong_author.json').read_text())
    nu = selected['rows'][0]['selector']['nu_head_required']
    competitors = []
    for a, b in zip(selected['rows'], wrong['rows']):
        assert a['lam'] == b['lam'] and a['hL'] == b['hL']
        Es = a['energies'][0] + selected['cells']*(selected['clock_energy']+nu)
        Ew = b['energies'][0] + wrong['cells']*(wrong['clock_energy']+nu)
        competitors.append(dict(lam=a['lam'], hL=a['hL'], nu_head=nu,
                                selected_M2_n2_energy=Es, wrong_M3_n1_energy=Ew,
                                wrong_minus_selected=Ew-Es,
                                scope='Same physical L=6 and microscopic coefficients; one even-token wrong-length competitor, not all-sector selection.'))
    reports['same_L6_competitor'] = competitors
    reports['timing_seconds'] = timing
    reports['runtime_seconds'] = time.monotonic()-started
    reports['scope'] = 'Independent literal finite-sector comparison; no CFT or ground-sector assertion.'
    reports['output_sha256'] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in args.output_dir.glob('*.json')}
    (args.output_dir/'comparison.json').write_text(json.dumps(reports, indent=2)+'\n')
    print('INDEPENDENT COMPARISON PASS', json.dumps(reports), flush=True)


if __name__ == '__main__':
    main()
