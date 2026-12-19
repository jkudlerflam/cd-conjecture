"""Four separated filters of the physical P2 quadratures, K1 and D2."""
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qubit_energy_vertex_20261219"))
from vertex import MAT, Z, step_right, add, identity, matrix

PROBES=("B","K","K1","D2")


def box():
    f=5*np.pi/24
    a=np.ones(10)
    a[0]=a[-1]=-np.sin(4*f)/(2*np.sin(f/2)*np.cos(4.5*f))
    a/=a.sum()
    return np.convolve(np.convolve(a,a),a)


def windows(L):
    assert L in (128,256)
    h=box()
    Q=[]
    for centers in ([2,3],[6,7]):
        if L==128:
            centers=centers[:1]
        rows=np.zeros((len(centers),L))
        for j,c in enumerate(centers):
            i=c*L//16
            rows[j,i-14:i+14]=h
        Q.append(rows)
    outer,inner=Q
    ix,jx=[np.flatnonzero(w.sum(axis=0)) for w in Q]
    assert ix[0]>=1 and ix[-1]+3<=jx[0] and jx[-1]+2<=L//2
    return outer,inner


def sweep(m,base,start,end,W,left):
    """Carry partial X and Y strings and add the chosen weighted endpoints."""
    step=1 if left else -1
    order=range(start,end) if left else range(start-1,end-1,-1)
    # At the last site no more open strings are needed.
    prev=old=None
    result=[{} for _ in range(4*len(W))]
    for i in order:
        def move(row,ch="I",parity=0):
            if left:
                return Z._transfer(m,i,row,parity,MAT[ch])[0]
            return step_right(m,i,(row,parity),MAT[ch])[0]

        result=[move(row) if row else {} for row in result]
        j=i-step
        if prev:
            weight=W[:,i]+W[:,j]
            if np.any(weight):
                for row,ch in zip(prev,"XY"):
                    q=move(row,ch,1)
                    for k in np.flatnonzero(weight):
                        add(result[4*k+2],q,weight[k]/4)
        if old and np.any(W[:,j]):
            s=(-1)**int(j-1)  # stagger at the left endpoint, also in reverse
            for row,ch,factors in [(old[0],"X",[(0,s)]),
                                   (old[1],"Y",[(0,-s)]),
                                   (old[0],"Y",[(1,s),(3,step)]),
                                   (old[1],"X",[(1,s),(3,-step)])]:
                q=move(row,ch,1)
                for k in np.flatnonzero(W[:,j]):
                    for idx,c in factors:
                        add(result[4*k+idx],q,c*W[k,j]/2)
        old=tuple(move(row,"I",1) for row in prev) if prev and np.any(W[:,i]) else None
        prev=(tuple(move(base,ch) for ch in "XY")
              if i!=order[-1] and np.any(W[:,i]+W[:,i+step]) else None)
        base=move(base)
    return [base]+result


def side(m,outer,inner,left,start,verbose,sweeper,width):
    ix=np.flatnonzero(np.any(outer,axis=0))
    lo,cut=ix[0]-width,ix[-1]+width+1
    assert 0<=lo<cut<=m.L
    if not left:
        lo,cut=cut,lo
    first=sweeper(m,identity(m,lo,left),lo,cut,outer,left)
    rows=[]
    for j,base in enumerate(first):
        rows.extend(sweeper(m,base,cut,m.L//2,inner,left))
        if verbose:
            print("left" if left else "right",j,"elapsed",monotonic()-start,flush=True)
    return rows


def compute(m,outer,inner,verbose=True,sweeper=sweep,width=1):
    start=monotonic()
    l=side(m,outer,inner,True,start,verbose,sweeper,width)
    r=side(m,outer[:,::-1],inner[:,::-1],False,start,verbose,sweeper,width)
    a,b=4*len(outer)+1,4*len(inner)+1
    table=matrix(l,r).reshape(a,b,a,b).swapaxes(2,3)
    err=max(abs(table[(0,)*4]-1),np.max(abs(table.imag)))
    assert err<1.e-9 and np.isfinite(table).all()
    return table.real,float(err)


def main(plan,tag,*,sweeper=sweep,width=1,probes=PROBES,suffix="mixed"):
    start=monotonic()
    spec,=[r for r in json.loads(Path(plan).read_text())["runs"] if r["tag"]==tag]
    assert spec["model"]==dict(name="fourterm",delta=.1875,hfield=1.783)
    assert Path(tag).name==tag
    folder=Path.home()/"cd-conjecture/ckpt/d2c2_20261211"/tag
    tensor,record=folder/"mps.npz",folder/"record.json"
    raw=record.read_bytes()
    rec=json.loads(raw)
    assert rec["tag"]==tag and rec["status"]=="done"
    for key in ("L","P","seed","model"):
        assert rec["run"][key]==spec[key]
    stamp=tensor.stat()
    with tensor.open("rb") as fd:
        digest=hashlib.file_digest(fd,"sha256").hexdigest()
    m,extra=Z.MPS.load(tensor)
    assert (m.L,m.P)==(spec["L"],spec["P"])
    if extra:
        obj=json.loads(extra)
        assert obj["rec"]["tag"]==tag and obj["rec"]["status"]=="done"
        assert obj.get("mid") is None
    assert stamp.st_mtime_ns==tensor.stat().st_mtime_ns and record.read_bytes()==raw
    m.schmidt_form()
    err=float(np.max(abs(np.array(m.entropies())-rec["stages"][-1]["S"])))
    assert err<1.e-8
    print("entropy",err,"elapsed",monotonic()-start,flush=True)
    a,b=windows(m.L)
    table,check=compute(m,a,b,sweeper=sweeper,width=width)
    meta=dict(tag=tag,run=spec,probes=probes,source_sha256=digest,entropy_err=err,
              record_sha256=hashlib.sha256(raw).hexdigest(),internal_err=check,
              elapsed=monotonic()-start)
    np.savez_compressed(Path("../results")/(tag+"_"+suffix+".npz"),table=table,
                        outer=a,inner=b,extra=json.dumps(meta))
    print("completed",tag,check,meta["elapsed"],flush=True)


if __name__=="__main__":
    main(*sys.argv[1:])
