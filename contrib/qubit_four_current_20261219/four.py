"""Four disjoint current filters contracted on read-only IAS Z2 states."""
import hashlib
import json
import sys
from pathlib import Path
from time import monotonic

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"qubit_energy_vertex_20261219"))
from vertex import Z, MAT, step_right, NAMES, add, pair, matrix, identity, endpoints, window


def filters(L):
    assert L in (128,256)
    w=L//32
    out=[]
    for locs in [(4,6),(12,13)]:
        a=np.zeros((2,L))
        for j,k in enumerate(locs):
            for shift in (0,-1):
                ix,weights=window(k*w+shift,w)
                a[j,ix]+=weights/2
        out.append(a)
    assert np.flatnonzero(out[0].sum(axis=0))[-1]+3<=np.flatnonzero(out[1].sum(axis=0))[0]
    assert np.flatnonzero(out[1].sum(axis=0))[-1]+2<=L//2
    return out


def block(m,base,cut,W,left):
    """Propagate through the inner filters using at most two pending site factors."""
    step=1 if left else -1
    center=m.L//2
    order=range(cut,center) if left else range(cut-1,center-1,-1)
    pending=[None,None]
    result=[{} for _ in range(4*len(W))]
    for i in order:
        def transfer(row,ch="I",parity=0):
            if left:
                return Z._transfer(m,i,row,parity,MAT[ch])[0]
            return step_right(m,i,(row,parity),MAT[ch])[0]

        result=[transfer(x) if x else {} for x in result]
        wi,wj=W[:,i],W[:,i-step]
        if np.any(wi):
            z=transfer(base,"Z")
            for j in np.flatnonzero(wi):
                add(result[4*j],z,-.5*wi[j])
        if pending[0] and np.any(wi+wj):
            a,b=pending[0]
            for row,ch,idx,sign in [(a,"Y",1,step),(b,"X",1,-step),
                                    (a,"X",2,1),(b,"Y",2,1)]:
                r=transfer(row,ch,1)
                for j in np.flatnonzero(wi+wj):
                    add(result[4*j+idx],r,sign*(wi[j]+wj[j])/4)
        if pending[1] and np.any(wj):
            a,b=pending[1]
            for row,ch,sign in [(a,"Y",step),(b,"X",-step)]:
                r=transfer(row,ch,1)
                for j in np.flatnonzero(wj):
                    add(result[4*j+3],r,sign*wj[j]/2)
        pending=[(transfer(base,"X"),transfer(base,"Y")),
                 tuple(transfer(x,"I",1) for x in pending[0]) if pending[0] else None]
        base=transfer(base)
    return [base]+result


def half(m,outer,inner,left,start,verbose):
    cut,insertions,means=endpoints(m,outer,left)
    rows=[]
    for j,base in enumerate([identity(m,cut,left)]+insertions):
        data=block(m,base,cut,inner,left)
        if j==0:
            opp=identity(m,m.L//2,not left)
            core=np.array([pair(x,opp) for x in data[1:]])
        for x,c in zip(data[1:],core):
            add(x,data[0],-c)
        rows.extend(data)
        if verbose:
            print("left" if left else "right",j,"elapsed",monotonic()-start,flush=True)
    return rows,means,core


def compute(m,outer,inner,verbose=True):
    start=monotonic()
    L,x,y=half(m,outer,inner,True,start,verbose)
    R,v,u=half(m,outer[:,::-1],inner[:,::-1],False,start,verbose)
    # Axes are physical positions in increasing order, index zero denotes identity.
    table=matrix(L,R).reshape(len(x)+1,len(y)+1,len(v)+1,len(u)+1).swapaxes(2,3)
    err=max(abs(table[(0,)*4]-1),*(np.max(abs(z.imag)) for z in (table,x,y,u,v)))
    for i in range(4):
        err=max(err,np.max(abs(np.moveaxis(table,i,0)[1:,0,0,0])))
    assert err<1.e-9 and np.all(np.isfinite(table))
    return table.real,[a.real for a in (x,y,u,v)],float(err)

def main(plan,tag):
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
    a,b=filters(m.L)
    table,means,check=compute(m,a,b)
    meta=dict(tag=tag,run=spec,probes=NAMES[:4],source_sha256=digest,entropy_err=err,
              record_sha256=hashlib.sha256(raw).hexdigest(),internal_err=check,
              elapsed=monotonic()-start)
    np.savez_compressed(Path("../results")/(tag+"_four.npz"),table=table,
                        means=means,outer=a,inner=b,extra=json.dumps(meta))
    print("completed",tag,check,meta["elapsed"],flush=True)


if __name__=="__main__":
    main(*sys.argv[1:])
