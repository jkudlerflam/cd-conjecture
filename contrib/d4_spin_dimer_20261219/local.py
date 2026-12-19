"""Compare the ungrouped high inverse to the proposed contact operators."""
import numpy as np
from functools import reduce

I=np.eye(2)
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.])


def at(n,j,O):
    return reduce(np.kron,[O if i==j else I for i in range(n)])


def check(n,F):
    Id=np.eye(2**n)
    L=[at(n,i,Z)@at(n,i+1,X) for i in range(n-1)]
    P=[(Id-T)/2 for T in L]
    D=sum(P)
    if n==2:
        G=D
    else:
        assert np.linalg.eigvalsh(D).min()>.29
        G=np.linalg.inv(D)
    # Original word = p carriers, one bit, n-p-1 carriers.
    V=[]
    W=[]
    for p in range(1,3):
        t=n-p-1
        if not 0<=t<=2:
            continue
        initial=Id
        if p==2:
            initial=initial@(Id-P[0])
        if t==2:
            initial=initial@(Id-P[-1])
        M=at(n,p,F)@initial
        V.append(P[p-1]@M)
        if n==4:
            W.append((P[0] if p==1 else L[1]@P[2])@M/2)
        elif n==5:
            W.append(np.sqrt(2/11)*M)
        else:
            W.append(np.zeros_like(M))
    raw=np.block([[(v.conj().T@u if i==j else 0)-v.conj().T@G@u
                   for j,u in enumerate(V)] for i,v in enumerate(V)])
    joined=np.hstack(W)
    err=np.max(abs(raw-joined.conj().T@joined))
    rank=np.linalg.matrix_rank(raw,1.e-10)
    assert err<1.e-12
    return err,rank


if __name__=="__main__":
    for i,F in enumerate([I,np.array([[1.,0.],[0.,0.]]),
                          np.array([[1.,1j],[.3-.2j,-2.]])]):
        for n in range(2,6):
            error,rank=check(n,F)
            print("map",i,"run",n,"rank",rank,"error < 1e-12")
