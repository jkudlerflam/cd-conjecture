"""Connected physical energy-flux vertex on the existing four-term states."""
from collections import defaultdict
import sys
from time import monotonic
import numpy as np
from vertex import MAT,Z,advance,endpoints,identity,main,matrix
from ops import J


def flux(m,W,verbose=True):
    start=monotonic()
    lo,left,a=endpoints(m,W,True)
    hi,right,b=endpoints(m,W[:,::-1],False)
    assert hi>=lo+3
    centres=np.arange(lo+1,hi-1)
    stash={}
    for j in centres:
        stash[j]=left
        left=advance(m,left,j-1,True)
    if verbose:
        print("centres",centres[[0,-1]],"elapsed",monotonic()-start,flush=True)
    words=defaultdict(list)
    for s,c in J.items():
        assert s[0]==s[-1]=="I"
        words[s[1:3]].append((s[3],c))
    out=np.empty((len(centres),len(a),len(b)),complex)
    mean=np.empty(len(centres),complex)
    ref,check=None,0.
    for t in reversed(range(len(centres))):
        j=centres[t]
        L=stash.pop(j)+[identity(m,j-1,True)]
        R=right+[identity(m,j+2,False)]
        back={p:advance(m,R,j+1,False,p) for p in "IXYZ"}
        z=np.zeros((len(L),len(R)),complex)
        for x in "IXYZ":
            first=advance(m,L,j-1,True,x)
            if x=="I":
                base=matrix(advance(m,first,j,True),back["I"])
                if ref is None:
                    ref=base
                check=max(check,np.max(abs(base-ref)),np.max(abs(base[-1,:-1])),
                          np.max(abs(base[:-1,-1])),abs(base[-1,-1]-1))
            for (op,y),tails in words.items():
                if x!=op:
                    continue
                pair=[Z._transfer(m,j,row,int(x in "XY"),MAT[y])[0] for row in first]
                for p,c in tails:
                    z+=c*matrix(pair,back[p])
        right=back["I"][:-1]
        mean[t]=z[-1,-1]
        out[t]=z[:-1,:-1]-mean[t]*base[:-1,:-1]
        if verbose and t%8==0:
            print("remaining",t,"elapsed",monotonic()-start,flush=True)
    vals=[a,b,ref[:-1,:-1],mean,out]
    check=float(max(check,*(np.max(abs(v.imag)) for v in vals)))
    assert check<1e-8 and all(np.isfinite(v).all() for v in vals)
    return centres,[v.real for v in vals],check


if __name__=="__main__":
    main(*sys.argv[1:],measure=flux,suffix="flux")
