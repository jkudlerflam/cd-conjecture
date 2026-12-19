"""Read a compact selection or export and validate a four-window contraction."""
import csv
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from calibrate import geometries,calibration,get,neutral,PAIRS
from response import response


def required(size):
    for idx in np.ndindex((size,)*4):
        a=sorted((i-1)%4+1 for i in idx if i)
        if (a in [[1],[1,1],[2,2],[1,1,1,1],[1,1,2,2],[2,2,2,2]]
            or (len(a)==3 and a[:2]==[1,2] and a[2]>=3)
            or (len(a)==2 and a[0]>=3)
            or (len(a)==4 and a[:2] in [[1,1],[2,2]] and a[2]>=3)):
            yield idx


def write(path,out):
    with np.load(path,allow_pickle=False) as d:
        meta=json.loads(str(d["extra"]))
        tag=meta["tag"]
        assert meta["probes"]==["B","K","K1","D2"]
        t=d["table"]
        L=meta["run"]["L"]
        n={128:5,256:9}[L]
        assert np.isfinite(t).all() and t.shape==(n,)*4
        with np.load(Path("../qubit_pair_matrix_20261219/data")/(tag+".npz"),
                     allow_pickle=False) as v:
            old=json.loads(str(v["extra"]))
            for k in ["tag","run","source_sha256","record_sha256"]:
                assert old[k]==meta[k]
            a,b=d["outer"],d["inner"]
            x=np.vstack([a,b,b[:,::-1],a[:,::-1]])
            assert np.all(x[:,[0,L-2,L-1]]==0)
            ref=x[:,1:L-2]@(2*v["means"][:,0]*(-1)**np.arange(L-3))
            measured=[get(t,{j:k}) for j in range(4) for k in range(1,n,4)]
            err=np.max(abs(ref-measured))
            assert err<1.e-9
        odd=max(abs(t[idx]) for idx in np.ndindex(t.shape)
                if sum(i>0 and (i-1)%4!=0 for i in idx)%2)
        print(tag,meta["source_sha256"],meta["record_sha256"])
        print("entropy %.4g internal %.4g pair_mean %.4g largest_odd %.4g"%
              (meta["entropy_err"],meta["internal_err"],err,odd))
        with open(out,"w",newline="") as f:
            c=csv.writer(f,lineterminator="\n")
            c.writerow(["x1","x2","x3","x4","moment"])
            for idx in required(n):
                c.writerow([*idx,repr(float(t[idx]))])
    z=load(out)
    for loc,r in geometries(t):
        s=z[np.ix_(*[[0,*range(4*k+1,4*k+5)] for k in loc])]
        assert list(neutral(r))==list(neutral(s))
        assert list(response(r,.78))==list(response(s,.78))


def load(path):
    with open(path,newline="") as f:
        c=csv.reader(f)
        assert next(c)==["x1","x2","x3","x4","moment"]
        rows=list(c)
    n=1+max(max(map(int,row[:-1])) for row in rows)
    assert n in (5,9)
    t=np.zeros((n,)*4)
    for row,idx in zip(rows,required(n),strict=True):
        assert tuple(map(int,row[:-1]))==idx
        t[idx]=float(row[-1])
    assert np.isfinite(t).all()
    return t


def summary(vals):
    return " ".join("%.6g"%x for x in [min(vals),np.median(vals),max(vals)])


def report(table):
    t,hi,cells=calibration(table)
    print("witness t %s = %.11g lambda %.11g max_log %.9g cells %d"%
          (t,float(t),float(hi),log(float(hi)),cells))
    def ratio(row):
        p,q=row
        def val(a):
            return sum(x*t**j for j,x in enumerate(a))
        return val(p)/val(q)
    rows={"cycle3":[],"cycle4":[],"second33":[],"second34":[],"second44":[]}
    u,v,r,means=[],[],[],[]
    for loc,z in geometries(table):
        means.extend(get(z,{i:1}) for i in range(4))
        for i,j in PAIRS:
            u.append(get(z,{i:1,j:1}))
            v.append(get(z,{i:2,j:2}))
        r.extend(float(ratio(row)) for row in neutral(z))
        for kind,ids,terms,rel in response(z,float(t)):
            key=kind+("".join(map(str,sorted(ids[-2:]))) if kind=="second" else str(ids[-1]))
            rows[key].append((abs(rel),sum(abs(x) for x in terms),loc,ids))
    assert abs(max(max(r),1/min(r))-float(hi))<1.e-9
    for name,arr in [("B",means),("BB",u),("KK",v),("BB/KK",np.divide(u,v)),
                     ("G",np.array(u)+float(t)*np.array(v)),("P/Q",r)]:
        print(name,"min median max",summary(arr))
    print("placement count residual_min med max scale_min med max worst_geometry worst_indices")
    for key,data in rows.items():
        assert all(np.isfinite(x) and scale>0 for x,scale,loc,ids in data)
        worst=max(data)
        print(key,len(data),summary([x[0] for x in data]),summary([x[1] for x in data]),
              "".join(map(str,worst[2])),"".join(map(str,worst[3])))


if __name__=="__main__":
    if len(sys.argv)==3:
        write(*sys.argv[1:])
    report(load(sys.argv[-1]))
