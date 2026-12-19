"""Two-hole convergence in the two boxes at hopping one."""
from itertools import combinations
from math import pi
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from holes import block, spread
from hole_proof import correction, words, Q


def windows():
    X=correction()
    for k in (1,2):
        D,V=block(8,k,spread(8))
        A=D+V
        B=words(8,k)
        for i,x in enumerate(B):
            for j,y in enumerate(B):
                if x[-1]==y[-1]:
                    A[i,j]+=X.get((x[:-1],y[:-1]),0)/Q
                if x[0]==y[0]:
                    A[i,j]-=X.get((x[1:],y[1:]),0)/Q
        if k==1:
            assert np.max(abs(A.sum(axis=0)))<1e-14
        assert np.min(np.linalg.eigvalsh(A))>=-1e-14
        yield A


def energies(m):
    A1,A2=windows()
    basis=list(combinations(range(m),2))
    idx=dict(zip(basis,range(len(basis))))
    size=len(idx)
    N=sp.lil_matrix((size,)*2)
    D=sp.lil_matrix((size,)*2)
    for l in range(m-7):
        w=range(l,l+8)
        for s in [None,*range(l),*range(l+8,m)]:
            if s is None:
                a=[idx[x] for x in combinations(w,2)]
                M=A2
            else:
                a=[idx[tuple(sorted((s,i)))] for i in w]
                M=A1
            N[np.ix_(a,a)]+=M
    for a,(i,j) in enumerate(basis):
        D[a,a]=4-2/3*(j==i+1)
        for k in [1,-1]:
            for b in ((i+k,j),(i,j+k)):
                if b in idx:
                    D[a,idx[b]]=-1
            if j==i+1 and (i+k,j+k) in idx:
                D[a,idx[i+k,j+k]]=1
    return [eigsh(A.tocsr(),k=1,which="SA",v0=np.ones(size),
                  return_eigenvectors=False,tol=1e-10)[0]*m*m/pi**2 for A in (N,D)]


if __name__=="__main__":
    print("m, scaled two-hole energies in units pi^2. Limits N=1 and D=5")
    for m in (16,32,64):
        a,b=energies(m)
        print(m,"%.9f %.9f"%(a,b))
    assert abs(a-1)<.2 and abs(b-5)<.5
