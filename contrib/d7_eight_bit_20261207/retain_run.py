"""Verify and retain the small completed IAS records from the eight-bit round."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil
import tarfile

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]


def retain(name):
    if Path(name).name!=name or not name.startswith('d7a07-'):
        raise ValueError('Expected a Team A December 7 run.')
    source=ROOT/'runs/typhon'/name
    job=(source/'job-id').read_text().strip().split(';')[0]
    with (source/'accounting.psv').open() as f:
        row=next(r for r in csv.DictReader(f,delimiter='|') if r['JobIDRaw']==job)
    assert row['State']=='COMPLETED' and row['ExitCode']=='0:0',row
    manifest=json.loads((source/'manifest.json').read_text())
    assert manifest['run']==name and int(row['AllocCPUS'])==int(manifest['resources']['cpus-per-task'])
    snap=source/'snapshot.tar.gz'
    digest=sha256(snap.read_bytes()).hexdigest()
    assert digest==(source/'snapshot.sha256').read_text().split()[0]
    with tarfile.open(snap) as archive:
        assert json.load(archive.extractfile('manifest.json'))==manifest
        sources={f:sha256(archive.extractfile('src/'+f).read()).hexdigest() for f in manifest['files']}
    results=sorted((source/'results').glob('*.json'))
    assert results
    files=[source/k for k in ('manifest.json','snapshot.sha256','snapshot.tar.gz','job-id','accounting.psv')]
    files.extend(source/'logs'/k for k in (job+'.out',job+'.err','runtime.json'))
    dest=BASE/'data'/name
    for f in files+results:
        assert f.stat().st_size<6_000_000,f
        target=dest/f.relative_to(source)
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(f,target)
    summary=dict(accounting=row,snapshot_sha256=digest,source_sha256=sources,
                 result_sha256={f.name:sha256(f.read_bytes()).hexdigest() for f in results})
    (dest/'verified.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(name,job,row['State'],row['ExitCode'],row['Elapsed'],digest)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('runs',nargs='+')
    for name in p.parse_args().runs:
        retain(name)
