"""Verify the four windows, preserve every even moment and compare the spans."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from span_fit import report,self_test
from calibrate import calibration
from inspect_phase import load as previous, required


def indices(n):
    for idx in np.ndindex((n,)*4):
        if sum(x>0 and x%2==0 for x in idx)%2==0:
            yield idx


def write(path,out):
    with np.load(path,allow_pickle=False) as d:
        meta=json.loads(str(d["extra"]))
        tag=meta["tag"]
        assert meta["probes"]==["B2","K2","B3","K3"]
        t=d["table"]
        L=meta["run"]["L"]
        n={128:5,256:9}[L]
        assert np.isfinite(t).all() and t.shape==(n,)*4
        with np.load(Path("../qubit_pair_matrix_20261219/data")/(tag+".npz"),
                     allow_pickle=False) as v:
            old=json.loads(str(v["extra"]))
            for k in ["tag","run","source_sha256","record_sha256"]:
                assert old[k]==meta[k]
            W=np.vstack([d["outer"],d["inner"],d["inner"][:,::-1],d["outer"][:,::-1]])
            assert not np.any(W[:,[0,1,L-2,L-1]])
            avg=2*v["means"][:,1].imag*(-1)**np.arange(L-3)
            B3=(W[:,2:L-1]+W[:,1:L-2])@avg/2
            measured=[t[tuple(idx if i==j else 0 for j in range(4))]
                      for i in range(4) for idx in range(3,n,4)]
            err=max(abs(B3-measured))
            assert err<1.e-8
        source=Path(out).name.removeprefix("spans_")
        v=previous(source)
        ref=[idx for idx in required(n) if all(i==0 or (i-1)%4<2 for i in idx)]
        check=max(abs(v[idx]-t[idx]) for idx in ref)
        assert check<1.e-9
        odd=max(abs(t[idx]) for idx in np.ndindex(t.shape)
                if sum(i>0 and i%2==0 for i in idx)%2)
        print(tag,meta["source_sha256"],meta["record_sha256"])
        print("entropy %.4g internal %.4g P3_mean %.4g common_P2 %.4g largest_odd %.4g"%
              (meta["entropy_err"],meta["internal_err"],err,check,odd),flush=True)
        with open(out,"w",newline="") as f:
            c=csv.writer(f,lineterminator="\n")
            c.writerow(["x1","x2","x3","x4","moment"])
            for idx in indices(n):
                c.writerow([*idx,repr(float(t[idx]))])
    saved=read(out)
    assert all(saved[idx]==t[idx] for idx in indices(n))


def read(path):
    with open(path,newline="") as f:
        c=csv.reader(f)
        assert next(c)==["x1","x2","x3","x4","moment"]
        rows=list(c)
    n=1+max(max(map(int,r[:-1])) for r in rows)
    assert n in (5,9)
    t=np.zeros((n,)*4)
    for row,idx in zip(rows,indices(n),strict=True):
        assert tuple(map(int,row[:-1]))==idx
        t[idx]=float(row[-1])
    assert np.isfinite(t).all() and abs(t.flat[0]-1)<1.e-8
    return t


def analyze(t):
    print("orders rows epsilon_low epsilon_high r_B r_K active_directions")
    report(t)
    for d in (2,3):
        # Place the chosen quadratures in slots 1 and 2.
        ix=[0]
        for i in range((len(t)-1)//4):
            k=4*i+2*(d-2)
            ix.extend((k+1,k+2,k+1,k+2))
        x,v,_=calibration(t[np.ix_(ix,ix,ix,ix)])
        print(d,"neutral t %.9f lambda %.9f"%(x,v))


if __name__=="__main__":
    self_test()
    if len(sys.argv)==3:
        write(*sys.argv[1:])
    t=read(sys.argv[-1])
    analyze(t)
    if len(t)==9:
        print("0000")
        analyze(t[:5,:5,:5,:5])
