"""Verify accounting and hashes of a fetched Team C WR1 run and retain it."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import tarfile

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def retain(name):
    if not name.startswith('uc29-c-wr1-') or Path(name).name!=name:
        raise ValueError('Expected a Team C WR1 run')
    src=REPO/'runs/typhon'/name
    dest=HERE/'data'/name
    job=(src/'job-id').read_text().strip().split(';')[0]
    with (src/'accounting.psv').open() as f:
        row=next(r for r in csv.DictReader(f,delimiter='|') if r['JobIDRaw']==job)
    manifest=json.loads((src/'manifest.json').read_text())
    assert row['State']=='COMPLETED' and row['ExitCode']=='0:0' and manifest['run']==name
    assert int(row['AllocCPUS'])==int(manifest['resources']['cpus-per-task'])==1
    assert row['ReqMem']=='2G' and row['Timelimit']=='00:05:00'
    archive=src/'snapshot.tar.gz'
    h=digest(archive)
    assert h==(src/'snapshot.sha256').read_text().split()[0]
    with tarfile.open(archive) as tar:
        assert json.load(tar.extractfile('manifest.json'))==manifest
        hashes={f:hashlib.sha256(tar.extractfile('src/'+f).read()).hexdigest()
                for f in manifest['files']}
    names=['accounting.psv','job-id','manifest.json','snapshot.tar.gz','snapshot.sha256',
           'logs/'+job+'.out','logs/'+job+'.err','logs/runtime.json']
    outputs=sorted((src/'results').glob('*.json'))
    assert outputs
    for path in [src/n for n in names]+outputs:
        if path.stat().st_size>3_000_000:
            raise ValueError(f'Keep large output remotely: {path}')
        target=dest/path.relative_to(src)
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(path,target)
    record=dict(run=name,accounting=row,snapshot_sha256=h,source_sha256=hashes,
                result_sha256={o.name:digest(o) for o in outputs})
    (dest/'verified.json').write_text(json.dumps(record,indent=2)+'\n')
    print(job,row['State'],row['ExitCode'],row['Elapsed'],h)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',nargs='+')
    for run in parser.parse_args().run:
        retain(run)
