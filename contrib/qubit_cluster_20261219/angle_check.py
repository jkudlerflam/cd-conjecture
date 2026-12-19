"""Finite full qubit check of the angular density deficit at z=-1."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from dressing import matrices


def calc(L):
    D,T,W=matrices(L,1.,4/3)
    w=W.tocoo()
    for k,(x,y) in enumerate(zip(w.row,w.col)):
        if x!=y:
            w.data[k]=np.exp(1j*np.sign(w.data[k].imag)*1.53)/2
    W=w.tocsr()
    assert abs(W-W.getH()).sum()==0
    occ=np.array([i.bit_count() for i in range(2**L)])/L
    v=np.cos(np.arange(len(occ)))*1e-4
    v[(2**L-1)//3]=1.
    out=[]
    for eps in (.06,.03,.015):
        H=sp.diags(D)+eps*T+eps**2*W
        E,V=eigsh(H,k=1,which="SA",tol=1e-13,v0=v)
        out.append(np.dot(abs(V[:,0])**2,.5-occ)/eps**2)
    print(L,*(f"{p:.10f}" for p in out))


if __name__=="__main__":
    print("L, density deficit over pairing squared at 0.06 0.03 0.015")
    for L in (8,10,12):
        calc(L)
