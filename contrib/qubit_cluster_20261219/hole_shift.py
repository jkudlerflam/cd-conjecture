"""One-hole fourth-order row before the change of number in the blockade."""
import numpy as np
import scipy.sparse as sp
from dressing import matrices


def row(L,u):
    mu=4*u-14/3
    D,T,W=matrices(L,u,mu)
    R=sp.diags((D>0)/np.maximum(1,D))
    def state(j):
        return sum(1<<((j+2*k+2)%L) for k in range((L-1)//2))
    basis=[state(2*r) for r in range(-2,3)]
    B=np.zeros((2**L,5))
    B[basis,range(5)]=1
    x=R@(T@B)
    Z=W@B-T@x
    e=-(mu+6)*L/4
    C=-Z.conj().T@(R@Z)+x.conj().T@((W@x)-e*x)
    v=np.array([1j**r for r in range(-2,3)])
    assert abs(Z[basis[2]]@v-e)<1e-10
    d=2*C[2]@v+L*u*u/2
    assert abs(d-(u*u/2+2*u/3-2/3))<1e-10,(d,C[2])
    print(L,u,round(d.real,10))


if __name__=="__main__":
    for L in [9,11,13]:
        for u in (.7,1.,2.):
            row(L,u)
