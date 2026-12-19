"""Full periodic spin comparison of the packed subtraction."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from dressing import matrices


def test(L,u,mu):
    a,T,W=matrices(L,u,mu)
    v=np.zeros(2**L)
    v[(2**L-1)//3]=1.
    assert not np.any(T@v)
    w=W@v+(mu+6)*L/4*v
    assert np.linalg.norm(w*a-w)<1e-12
    assert np.linalg.norm(T@w)<1e-12
    assert abs(np.vdot(w,w)/L-u*u/4)<1e-12
    err=[]
    den=[]
    occ=np.array([i.bit_count() for i in range(2**L)])/L
    for eps in (.08,.04,.02):
        H=sp.diags(a)+eps*T+eps**2*W
        E,V=eigsh(H,k=1,which="SA",tol=1e-12,v0=v+1e-4*np.cos(np.arange(len(v))))
        P=-2*E[0]/(L*eps**2)-2-(2+mu)/2-u*u*eps**2/2
        err.append(abs(P))
        den.append(abs(np.sum(abs(V[:,0])**2*(occ-.5))))
    print(L,"scaled pressure errors",*(f"{x:.7g}" for x in err))
    print(L,"density errors",*(f"{x:.7g}" for x in den))
    assert all(50<x/y<80 for x,y in zip(err,err[1:]))


if __name__=="__main__":
    for L in (8,12):
        test(L,1.,.5)
