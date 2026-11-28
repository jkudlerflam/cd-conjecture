"""Independent standard-library audit of fetched IAS results, no large solve."""
from datetime import datetime, timezone
import cmath
import csv
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent
TEAM = HERE.parent


def uniform_reference(N):
    """Independent scalar loops for the canonical uniform two-fermion response."""
    L = 2 * N
    k = [2 * math.pi * (j - L / 2 + .5) / L for j in range(L)]
    e = [-2 * math.cos(q) for q in k]
    filled = [j for j in range(L) if e[j] < 0]
    empty = [j for j in range(L) if e[j] > 0]
    answer = 0.
    for h1, h2 in combinations(filled, 2):
        for p1, p2 in combinations(empty, 2):
            if (p1 + p2 - h1 - h2) % L:
                continue
            matrix_element = 2 / L * (math.cos(k[p1] - k[h1]) - math.cos(k[p1] - k[h2]))
            denominator = e[p1] + e[p2] - e[h1] - e[h2]
            answer += matrix_element ** 2 / denominator / N
    return answer


def audit(directory):
    result = json.loads((directory / 'results' / 'response.json').read_text())
    manifest = json.loads((directory / 'manifest.json').read_text())
    N, V = result['N'], result['V']
    assert N == V and N % 2 == 0
    assert result['status'] == 'completed'
    assert result['dimension'] == math.comb(N + V - 1, V)
    assert result['matrix']['nnz'] == 2 * N * math.comb(N + V - 2, N - 1)
    assert result['matrix']['asymmetry_nnz'] == 0
    digest = hashlib.sha256((directory / 'snapshot.tar.gz').read_bytes()).hexdigest()
    assert digest == (directory / 'snapshot.sha256').read_text().split()[0]
    with tarfile.open(directory / 'snapshot.tar.gz', 'r:gz') as archive:
        archived = {m.name: archive.extractfile(m).read() for m in archive.getmembers() if m.isfile()}
    source_name = next(k for k in archived if k.endswith('/compute/gap_response.py'))
    config_name = next(k for k in archived if k.endswith('/compute/n%d.json' % N))
    source_hash = hashlib.sha256(archived[source_name]).hexdigest()
    config_hash = hashlib.sha256(archived[config_name]).hexdigest()
    assert source_hash == result['provenance']['source_sha256']
    assert config_hash == result['provenance']['input_sha256']
    assert json.loads(archived[config_name]) == result['config']
    accounting = list(csv.DictReader((directory / 'accounting.psv').read_text().splitlines(), delimiter='|'))
    main = next(r for r in accounting if r['JobIDRaw'] == result['provenance']['slurm_job_id'])
    assert main['State'] == 'COMPLETED' and main['ExitCode'] == '0:0'
    assert main['AllocCPUS'] == str(manifest['resources']['cpus-per-task'])
    assert main['Partition'] == manifest['resources']['partition']
    assert main['Account'] == manifest['resources']['account']
    assert main['QOS'] == manifest['resources']['qos']
    requested_memory = main['ReqMem']
    unit = requested_memory[-1].upper()
    memory_limit_bytes = float(requested_memory[:-1]) * 1024 ** {'M': 2, 'G': 3, 'T': 4}[unit]
    assert result['peak_rss_bytes'] < memory_limit_bytes
    assert (directory / 'logs' / (main['JobIDRaw'] + '.err')).read_text() == ''
    final = result['solves'][-1]
    assert final['info'] == 0
    assert final['true_relative_residual'] < 1e-12
    assert result['ground']['residual_norm'] < 2e-13
    assert result['ground']['alpha_max_error'] < 2e-14
    assert abs(result['ground']['raw_norm'] - 1) < 2e-14
    alpha = .5 - 1 / (2 * N * N * math.sin(math.pi / (2 * N)) ** 2)
    assert abs(result['ground']['alpha_analytic'] - alpha) < 2e-15
    obs = final['observables']
    column = obs['G_column']
    gamma = [sum(column[j] * cmath.exp(-2j * math.pi * l * j / N) for j in range(N)) for l in range(N)]
    gamma_error = max(abs(a - b) for a, b in zip(gamma, obs['gamma']))
    assert gamma_error < 2e-14
    assert min(z.real for z in gamma) > 0
    assert abs(sum(z.real for z in gamma) / N - column[0]) < 2e-14
    M = 2 * column[0] - column[1] - column[-1]
    assert abs(M - obs['neighbor_M']) < 2e-14
    uniform = uniform_reference(N)
    assert abs(uniform - obs['gamma_zero']) < 2e-12
    assert result['period_10_compatible'] == (N % 10 == 0)
    # Proven finite-N spectral lower bound, evaluated here in floats.
    # It is a residual-based error diagnostic, not an interval enclosure.
    gap_lower = min(4 * math.sin(math.pi / (2 * N)),
                    4 * math.sin(math.pi / (2 * N * N)) ** 2 / math.sin(math.pi / (2 * N)))
    T_error = math.sqrt(alpha * (1 - alpha)) * final['true_residual_norm'] / gap_lower
    return dict(run=directory.name, N=N, V=V, dimension=result['dimension'],
                job_id=main['JobIDRaw'], state=main['State'], exit_code=main['ExitCode'],
                allocation_cpus=int(main['AllocCPUS']), requested_memory=main['ReqMem'],
                snapshot_sha256=digest, source_sha256=source_hash, config_sha256=config_hash,
                snapshot_and_provenance_verified=True, stderr_empty=True,
                raw_ground_norm=result['ground']['raw_norm'],
                ground_residual=result['ground']['residual_norm'],
                cg_true_residual=final['true_residual_norm'],
                cg_true_relative_residual=final['true_relative_residual'],
                last_tolerance_gamma_change=final['max_gamma_change_from_previous'],
                independent_DFT_max_error=gamma_error,
                independent_uniform_gamma=uniform, reported_uniform_gamma=obs['gamma_zero'],
                independent_uniform_error=abs(uniform - obs['gamma_zero']),
                smallest_nonzero_q=2 * math.pi / N,
                gamma_smallest_nonzero_q=obs['gamma_smallest_nonzero_q'],
                local_T=obs['local_T'], neighbor_M=obs['neighbor_M'],
                finite_N_gap_lower=gap_lower, residual_only_T_error_estimate=T_error,
                residual_only_gamma_error_estimate=N * T_error,
                error_estimate_scope='Floating residual diagnostic only; no interval roundoff or exact ground-state enclosure. Lower gap is finite-N and tends to zero.',
                period_10_compatible=result['period_10_compatible'],
                elapsed_seconds=result['timings']['total_seconds'], peak_rss_bytes=result['peak_rss_bytes'])


def main():
    records = [audit(d) for d in sorted((TEAM / 'results').glob('uc28-e-n*-*'))
               if (d / 'results' / 'response.json').exists()]
    out = dict(timestamp=datetime.now(timezone.utc).isoformat(), records=records,
               scope='Read-only independent artifact/provenance, exact dimension/count and finite-N normalization checks. No thermodynamic extrapolation or new many-body solve.')
    (HERE / 'ias_result_audit.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
