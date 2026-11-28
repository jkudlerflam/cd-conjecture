"""Verify small published IAS artifacts, source provenance and response controls.

Standard library only. Run with one or more result-directory arguments.
The archive is the actual working-tree snapshot uploaded to IAS, not a
reconstruction from the eventual Git commit.
"""
import argparse
import csv
import hashlib
import json
from math import comb
from pathlib import Path
import tarfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(directory):
    directory = Path(directory)
    manifest = json.loads((directory / 'manifest.json').read_text())
    report = json.loads((directory / 'results/response.json').read_text())
    job = (directory / 'job-id').read_text().strip().split(';')[0]
    records = list(csv.DictReader((directory / 'accounting.psv').read_text().splitlines(), delimiter='|'))
    rows = [row for row in records if row['JobIDRaw'] == job]
    assert len(rows) == 1, rows
    row = rows[0]
    assert row['State'] == 'COMPLETED' and row['ExitCode'] == '0:0', row
    assert report['status'] == 'completed'
    assert report['provenance']['slurm_job_id'] == job
    assert report['provenance']['hostname'].split('.')[0] == row['NodeList']
    assert int(report['provenance']['slurm_cpus_per_task']) == int(row['AllocCPUS'])
    archive = directory / 'snapshot.tar.gz'
    archive_sha = sha(archive.read_bytes())
    assert archive_sha == (directory / 'snapshot.sha256').read_text().split()[0]
    with tarfile.open(archive) as snapshot:
        source = 'contrib/unbounded_d10_numerics_20261128/compute/gap_response.py'
        input_path = report['provenance']['input']
        source_sha = sha(snapshot.extractfile('src/' + source).read())
        input_sha = sha(snapshot.extractfile('src/' + input_path).read())
        assert source_sha == report['provenance']['source_sha256']
        assert input_sha == report['provenance']['input_sha256']
        assert source in manifest['files'] and input_path in manifest['files']
    N, V = report['N'], report['V']
    assert report['dimension'] == comb(N + V - 1, V)
    assert report['physical_L'] == N + V
    assert report['matrix']['asymmetry_nnz'] == 0
    ground = report['ground']
    assert abs(ground['raw_norm'] - 1) < 2e-10
    assert ground['residual_norm'] < 2e-10
    assert ground['alpha_max_error'] < 2e-11
    assert ground['minimum_amplitude'] > 0
    assert len(report['solves']) >= 2
    for solve in report['solves']:
        assert solve['info'] == 0
        assert solve['true_relative_residual'] < max(5 * solve['rtol'], 5e-14)
        obs = solve['observables']
        assert min(obs['gamma']) >= -1e-10
        assert abs(sum(obs['gamma']) / N - obs['local_T']) < 1e-12
        assert obs['G_reflection_error'] < 1e-9
        assert obs['gamma_imaginary_error'] < 1e-9
    final = report['solves'][-1]
    assert final['max_gamma_change_from_previous'] < 1e-8
    assert report['canonical_zero_reference']['absolute_error'] < 2e-10
    baseline_error = None
    if N == V == 10:
        prior = json.loads((ROOT / 'contrib/markerless_thermodynamic_selector_20261118/checks.json').read_text())
        reference = next(x for x in prior['gap_responses'] if x['N'] == N)
        baseline_error = max(abs(a - b) for a, b in zip(reference['gamma'], final['observables']['gamma']))
        assert baseline_error < 3e-11
    return dict(run=manifest['run'], job=job, state=row['State'], exit_code=row['ExitCode'],
                snapshot_sha256=archive_sha, source_sha256=source_sha, input_sha256=input_sha,
                response_sha256=sha((directory / 'results/response.json').read_bytes()),
                N=N, V=V, dimension=report['dimension'],
                ground_residual=ground['residual_norm'],
                true_relative_response_residual=final['true_relative_residual'],
                max_gamma_tolerance_change=final['max_gamma_change_from_previous'],
                prior_N10_max_error=baseline_error,
                local_T=final['observables']['local_T'],
                gamma_zero=final['observables']['gamma_zero'],
                gamma_q1=final['observables']['gamma'][1],
                gamma_pi=final['observables']['gamma'][N // 2],
                neighbor_M=final['observables']['neighbor_M'],
                total_solver_seconds=report['timings']['total_seconds'],
                peak_rss_bytes=report['peak_rss_bytes'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directories', type=Path, nargs='+')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = [verify(path) for path in args.directories]
    rendered = json.dumps(data, indent=2) + '\n'
    if args.output:
        args.output.write_text(rendered)
    print(rendered, end='')
