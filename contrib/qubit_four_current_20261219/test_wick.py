"""Construct filtered Gaussian moments and one controlled four-point defect."""
from itertools import product
import numpy as np
from analyse import PAIRINGS,measure,report
from four import filters


def synthetic(L):
    a,b=filters(L)
    W=[a,b,b[:,::-1],a[:,::-1]]
    x=(np.arange(L)+.5)/L
    t=np.pi/(2*L)
    f=lambda q:(t/np.sin(np.pi*q/2))**2
    D=f(np.where(x[:,None]==x[None,:],1.,x[:,None]-x[None,:]))
    B=f(x[:,None]+x[None,:])
    signs=[1,1,-1,-1]
    c=np.ones((4,4,9,9))
    for i,j in product(range(4),repeat=2):
        for a,b in product(range(1,9),repeat=2):
            if signs[(a-1)%4]!=signs[(b-1)%4]:
                c[i,j,a,b]=0.
            else:
                v=signs[(a-1)%4]
                c[i,j,a,b]=-W[i][(a-1)//4]@(D+v*B)@W[j][(b-1)//4]
    arr=np.zeros((9,)*4)
    for r in np.ndindex(arr.shape):
        ix=np.flatnonzero(r)
        if len(ix)==0:
            arr[r]=1.
        if len(ix)==2:
            i,j=ix
            arr[r]=c[i,j,r[i],r[j]]
        if len(ix)==4:
            arr[r]=sum(c[i,j,r[i],r[j]]*c[k,l,r[k],r[l]] for i,j,k,l in PAIRINGS)
    m,q=report(arr,False)
    assert np.max(abs(m[:,:,3:]))<1.e-13 and np.max(abs(q))==0.
    e=.15
    arr[(1,)*4]*=(1+e)**2/(1-e)
    eps=measure(arr,(1,)*4)[-1]
    assert abs(eps-e)<1.e-12
    print(L,"Wick residual %.2e injected error %.4f"%(np.max(abs(m[:,:,3])),eps))


if __name__=="__main__":
    synthetic(128)
    synthetic(256)
