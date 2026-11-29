"""Retain and verify a completed, small Team A IAS search from the fetched run."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tarfile

BASE = Path(__file__).resolve().parent
REPO = BASE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def retain(run):
    if not run.startswith('uc29-a-') or Path(run).name != run:
        raise ValueError('Expected a Team A run name')
    src = REPO / 'runs' / 'typhon' / run
    job = (src/'job-id').read_text().strip().split(';')[0]
    with (src/'accounting.psv').open() as f:
        accounting = next(row for row in csv.DictReader(f,delimiter='|') if row['JobIDRaw']==job)
    assert accounting['State']=='COMPLETED' and accounting['ExitCode']=='0:0',accounting
    manifest=json.loads((src/'manifest.json').read_text())
    assert manifest['run']==run and int(accounting['AllocCPUS'])==int(manifest['resources']['cpus-per-task'])
    snapshot = src/'snapshot.tar.gz'
    assert digest(snapshot)==(src/'snapshot.sha256').read_text().split()[0]
    with tarfile.open(snapshot) as archive:
        assert json.load(archive.extractfile('manifest.json'))==manifest
        sources={name:hashlib.sha256(archive.extractfile('src/'+name).read()).hexdigest()
                 for name in manifest['files']}
    result_files=sorted((src/'results').glob('*.json'))
    assert result_files, 'Expected numerical JSON output'
    files=[src/name for name in ['accounting.psv','job-id','manifest.json','snapshot.tar.gz','snapshot.sha256']]
    files += [src/'logs'/name for name in (job+'.out', job+'.err','runtime.json')]
    files += result_files
    dest=BASE/'data'/run
    for file in files:
        if file.stat().st_size>5_000_000:
            raise ValueError(f'Inspect oversized diagnostic separately: {file.name}')
        target=dest/file.relative_to(src)
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(file,target)
    summary={'run':run,'accounting':accounting,'snapshot_sha256':digest(snapshot),
             'source_sha256':sources,'result_sha256':{p.name:digest(p) for p in result_files}}
    (dest/'verified.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(run,job,accounting['State'],accounting['ExitCode'],accounting['Elapsed'],digest(snapshot))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',nargs='+')
    for name in parser.parse_args().run:
        retain(name)
