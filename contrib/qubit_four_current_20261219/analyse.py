"""Equal-time Wick and centered three-current tests of the four-current files."""
from itertools import combinations,product
import json
import math
from pathlib import Path
import sys
import numpy as np


PROBES=("n","D1","K1","D2")
PAIRINGS=((0,1,2,3),(0,2,1,3),(0,3,1,2))


def compare(x,w,scale):
    """Necessary fractional error bound from separately movable centered signals."""
    d=abs(x-w)
    b=abs(x)+2*scale
    if b==0:
        return 0.,0.
    return ((x-w)/scale if scale else np.nan),2*d/(b+math.sqrt(b*b+4*scale*d))


def measure(table,indices):
    corr=np.eye(4)
    for i,j in combinations(range(4),2):
        key=tuple(v if k in (i,j) else 0 for k,v in enumerate(indices))
        corr[i,j]=corr[j,i]=table[key]
    terms=[corr[i,j]*corr[k,l] for i,j,k,l in PAIRINGS]
    x=table[indices]
    w=sum(terms)
    scale=sum(abs(t) for t in terms)
    rel,eps=compare(x,w,scale)
    return (x,w,scale,rel,eps)


def project(table,geometry):
    return table[np.ix_(*[[0]+list(range(1+4*j,5+4*j)) for j in geometry])]


def thirds(z,a):
    values=[]
    for ids in combinations(range(4),3):
        c=[]
        def at(S):
            return z[tuple(a if i in S else 0 for i in range(4))]
        for pair in combinations(ids,2):
            c.append(at(pair))
        div=math.sqrt(abs(math.prod(c)))
        if div>0:
            values.append(at(ids)/div)
    return values


def report(table,verbose=True):
    diag=[(a,)*4 for a in range(1,5)]
    mixed=list(dict.fromkeys(tuple(1 if i in s else 3 for i in range(4))
                             for s in combinations(range(4),2)))
    names=PROBES+tuple("".join("n" if i==1 else "K" for i in seq) for seq in mixed)
    sign=np.array([1,1,1,-1,-1])
    parity=np.einsum("a,b,c,d->abcd",sign,sign,sign,sign)
    leakage=0.
    out=[]
    m3=[]
    for geo in product(range(2),repeat=4):
        z=project(table,geo)
        leakage=max(leakage,np.max(abs(z[parity<0])))
        out.append([measure(z,seq) for seq in diag+mixed])
        m3.append([thirds(z,a) for a in range(1,5)])
    out=np.array(out)
    m3=np.array(m3)
    if verbose:
        print("largest_abs_forbidden %.4g"%leakage)
        print("probe 0000_centered4 Wick ratio_error error_min  all_ratio_min median max  all_error_min max")
        for j,name in enumerate(names):
            x,w,_,rel,e=out[0,j]
            r=out[:,j,3]
            eps=out[:,j,4]
            print(name,"%.8g %.8g %+.5f %.5f"%(x,w,rel,e),
                  "%+.5f %+.5f %+.5f %.5f %.5f"%(min(r),np.median(r),max(r),min(eps),max(eps)))
        print("probe normalized_abs_third_min median max")
        for i,name in enumerate(PROBES):
            r=abs(m3[:,i]).ravel()
            print(name,"%.6g %.6g %.6g"%(min(r),np.median(r),max(r)))
    return out,m3


def read(path):
    with np.load(path,allow_pickle=False) as data:
        meta=json.loads(str(data["extra"]))
        assert meta["probes"]==list(PROBES)
        table=data["table"]
        assert table.shape==(9,)*4 and np.all(np.isfinite(table))
        for name in ("outer","inner"):
            weights=data[name]
            assert np.allclose(weights.sum(axis=1),1.)
        print(meta["tag"],meta["source_sha256"],meta["record_sha256"])
        print("entropy_error %.3g internal_error %.3g"%(meta["entropy_err"],meta["internal_err"]))
        return report(table)


if __name__=="__main__":
    for arg in sys.argv[1:]:
        read(Path(arg))
