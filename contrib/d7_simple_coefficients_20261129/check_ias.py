"""Verify the fetched accounting, run snapshot, seed tables and literal checks."""
import argparse
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def inspect(run):
    manifest = json.loads((run/'manifest.json').read_text())
    job = (run/'job-id').read_text().strip()
    accounting = list(csv.DictReader((run/'accounting.psv').read_text().splitlines(), delimiter='|'))
    row, = [r for r in accounting if r['JobIDRaw'] == job]
    assert (row['State'],row['ExitCode'],row['AllocCPUS'],row['ReqMem']) == ('COMPLETED','0:0','1','2G')
    archive = run/'snapshot.tar.gz'
    archive_sha = digest(archive.read_bytes())
    assert archive_sha == (run/'snapshot.sha256').read_text().split()[0]
    with tarfile.open(archive) as tar:
        assert json.loads(tar.extractfile('manifest.json').read()) == manifest
        files = {p:digest(tar.extractfile('src/'+p).read()) for p in manifest['files']}
    output, = (run/'results').glob('*.json')
    raw = json.loads(output.read_text())
    result = dict(run=run.name, job=job, accounting=row, snapshot_sha256=archive_sha,
                  source_sha256=files, result=output.name, result_sha256=digest(output.read_bytes()))
    audited = {r['seed']:r for r in json.loads((HERE/'audit'/'roots.json').read_text())}
    if output.name == 'finite_conversion.json':
        residuals, hopping_diffs, slope_diffs = [], [], []
        for name, data in raw.items():
            r = audited['small_integers_n3' if name=='compact_integer_n3' else name]
            assert data['two_cell_fock_states'] == 2**(2*r['n'])
            diff = max(abs(x-y) for a,b in zip(data['leading_hopping'],r['hopping_tau']) for x,y in zip(a,b))
            sdiff = max(abs(a-b['slope_tau']) for a,b in zip(data['leading']['slopes'],r['roots']))
            assert diff < 1e-12 and sdiff < 1e-12
            assert data['leading']['unit_roots'] == 2*r['n']
            assert abs(data['leading']['min_pair_chord'] - r['tight_pair_chord_lower']) < 1e-9
            assert data['leading_full_fock_residual'] < 1e-11
            assert data['scalar_h0_residual'] < 1e-12 and data['odd_source_max'] < 1e-12
            hopping_diffs.append(diff)
            slope_diffs.append(sdiff)
            for sample in data['finite']:
                assert sample['solve_residual'] < 1e-11
                residuals.append(sample['direct_unnormalized_Feshbach_residual'])
                assert residuals[-1] < 1e-12
                spectrum = sample['quadratic_part']
                assert spectrum['max_root_residual'] is None or spectrum['max_root_residual'] < 1e-11
        result.update(max_literal_T_vs_independent=max(hopping_diffs),
                      max_signed_slope_vs_independent=max(slope_diffs),
                      max_raw_resolvent_identity_residual=max(residuals))
    else:
        if output.name == 'integer_n3.json':
            assert raw['counts']['rounded_tuples']==9_942_000
            assert raw['counts']['six_alternating']==7_197
            for rank,name in [('most_ties','tied_n3'),('small_integers','small_integers_n3')]:
                value, r = raw['best'][rank], audited[name]
                assert Fraction(value['Delta'])==Fraction(r['input']['delta'])
                assert Fraction(value['physical_lambda2g2_unit'])==Fraction(r['input']['scale'])
                fields, swaps = r['input']['fields'], r['input']['swaps']
                assert value['integers']==list(map(int,fields+swaps[0]+swaps[1]))
                assert abs(value['pair_chord']-r['tight_pair_chord_lower']) < 1e-8
                assert abs(value['min_abs_slope_tau']-r['minimum_abs_slope_tau_lower']) < 1e-12
        else:
            assert output.name=='collinear_n3.json'
            assert raw['gap_count'] == 2061 and raw['maximum_integer'] == 48
            assert raw['counts'] == {'shapes':3942000,'vieta_candidates':8578,'six_changes':0}
            assert raw['best'] == {}
        result['search_counts'] = raw['counts']
    return result


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('run',type=Path)
    args = ap.parse_args()
    print(json.dumps(inspect(args.run),indent=2))
