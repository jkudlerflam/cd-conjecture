"""Publish the centered moments used in the registered comparisons as small CSVs."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from analyse import PROBES,report


def required():
    # Repeated probes, mixed n and K1 pairs, or two n and two K1.
    for idx in np.ndindex((9,)*4):
        a=[(j-1)%4 for j in idx if j]
        if (len(a)>=2 and len(set(a))==1) or sorted(a) in ([0,2],[0,0,2,2]):
            yield idx


def write(path,out):
    with np.load(path,allow_pickle=False) as d:
        meta=json.loads(str(d["extra"]))
        tag=meta["tag"]
        assert meta["probes"]==list(PROBES)
        t=d["table"]
        assert np.isfinite(t).all() and t.shape==(9,)*4
        with np.load(Path("../qubit_pair_matrix_20261219/data")/(tag+".npz"),
                     allow_pickle=False) as v:
            old=json.loads(str(v["extra"]))
            for k in ["tag","run","source_sha256","record_sha256"]:
                assert old[k]==meta[k]
        with open(out,"w",newline="") as f:
            c=csv.writer(f,lineterminator="\n")
            c.writerow(["x1","x2","x3","x4","centered"])
            for idx in required():
                c.writerow([*idx,repr(float(t[idx]))])
    print(tag,"matched both input hashes",out)
    z=load(out)
    for a,b in zip(report(t,False),report(z,False)):
        np.testing.assert_array_equal(a,b)


def load(path):
    t=np.zeros((9,)*4)
    with open(path,newline="") as f:
        c=csv.reader(f)
        assert next(c)==["x1","x2","x3","x4","centered"]
        for row,idx in zip(c,required(),strict=True):
            assert tuple(map(int,row[:-1]))==idx
            t[idx]=float(row[-1])
    assert np.isfinite(t).all()
    return t


if __name__=="__main__":
    if len(sys.argv)==3:
        write(*sys.argv[1:])
    else:
        # The forbidden maximum on the selected rows can be smaller than on the full tensor.
        print("selected moments only")
        report(load(sys.argv[1]))
