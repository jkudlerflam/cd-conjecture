"""Fourth-order intermediate sectors versus terminal spectral functions."""
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
import numpy as np
from scipy.sparse import csc_matrix, eye, kron
from scipy.sparse.linalg import splu

spec=spec_from_file_location("edge",Path(__file__).resolve().parent.parent/
                             "edge_readout_20261219"/"check.py")
edge=module_from_spec(spec)
spec.loader.exec_module(edge)


def compute(n,t,shift,delta,phase=1):
    d=2**n
    m=2*d*(n+1)
    def leg(left):
        h,v=edge.leg(n,left)
        M=h+t*v
        P=[np.eye(m)[:,(2*(n if left else 0)+s)*d:(2*(n if left else 0)+s+1)*d]
           for s in (0,1)]
        return M,P,[np.linalg.solve(M,p) for p in P]
    L,U,X=leg(True)
    R,V,Y=leg(False)
    H=kron(csc_matrix(L),eye(m))+kron(eye(m),csc_matrix(R))+shift*eye(m*m)
    solve=splu(H.tocsc()).solve
    mixed=np.zeros((d*d,d*d),complex)
    second=mixed.copy()
    result=mixed.copy()
    for s in (0,1):
        A=np.kron(U[s].T@X[s],np.eye(d))+np.kron(np.eye(d),V[s].T@Y[s])
        second+=.5*A
        mixed+=.5*(-1)**s*A
        W=np.kron(X[s],V[s])+phase*np.kron(U[s],Y[s])
        result-=.5*W.conj().T@solve(W)
    result-=mixed@mixed/delta
    assert np.max(abs(second-np.eye(d*d)*np.trace(second)/(d*d)))<1.e-13
    direct,error=edge.coefficients(result,n)

    def residues(M,P,left):
        E,Q=np.linalg.eigh(M)
        assert E[0]>1.

        q=P[0].T@Q
        Z=np.diag([(-1)**x.bit_count() for x in range(d)])
        vectors=[]
        for i in range(n):
            a=np.zeros((d,d))
            for x in range(d):
                a[x^(1<<i),x]=(-1)**((x%(1<<i)).bit_count())
            T=a if left else 1j*Z@a
            vectors.append(-np.sum(q.conj()*(T@q),axis=0).real/d)
        return E,np.array(vectors)
    l,A=residues(L,U,True)
    r,B=residues(R,V,False)
    x,y=l[:,None],r[None,:]
    K=abs(1/x+phase/y)**2/(x+y+shift)+2/(delta*x*y)
    ref=A@K@B.T
    err=np.max(abs(ref-direct))
    assert err<5.e-15 and error<1.e-14
    if phase==1:
        q=(x+y-shift+shift**2/(x+y+shift))/(x*y)**2+2/(delta*x*y)
        np.testing.assert_allclose(q,K,rtol=2.e-14,atol=1.e-16)
    return direct,err


if __name__=="__main__":
    for n in (2,3):
        for shift,phase in ((-1,1),(0,1),(.5,1),(0,1j)):
            B,err=compute(n,.46,shift,1.,phase)
            if shift==0 and phase==1:
                assert np.linalg.matrix_rank(B,1.e-14)<=2
            print(n,"shift",shift,"phase",phase,"max error %.3g"%err)
