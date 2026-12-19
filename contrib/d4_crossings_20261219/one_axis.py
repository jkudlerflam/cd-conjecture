"""Check the projected exterior operator at every intermediate eigenspace."""
import numpy as np
from early import prod,X,Y,Z,I


def verify(n,h,m,field):
    q=2**n
    a=2*q
    e=np.eye(q)
    u,v,w,r=h
    blocks=[slice(a*j,a*(j+1)) for j in range(n+1)]
    walk=np.zeros(((n+1)*a,)*2)
    probe=np.zeros_like(walk)
    left=np.zeros_like(walk)
    for j,J in enumerate(blocks):
        walk[J,J]=prod(m*Z+field*(2*j-n)*I,e)
        if j<n:
            left[J,J]=prod(I,*([I]*(n-1)),X)
        if j:
            alpha=prod(*([Z]*(j-1)+[X]+[I]*(n-j)))
            H=np.block([[u*e,v*alpha],[w*alpha,r*e]])
            walk[J,blocks[j-1]]=H
            walk[blocks[j-1],J]=H.T
            probe[J,J]=prod(-Z,X,*([I]*(n-1)))
    E,C=np.linalg.eigh(walk)
    levels=2*(n+1)
    assert np.max(np.ptp(E.reshape(levels,q),axis=1))<1.e-10
    assert np.min(np.diff(E[::q]))>1.e-6
    V=C[:,:q]
    def error(op):
        tr=op.trace()/q
        return np.linalg.norm(op-tr*e,ord=2)
    for k,A in enumerate((probe,left)):
        W=C.T@A@V
        err=max(error(T.T@T) for T in np.split(W,levels))
        assert err<1.e-10
        print(n,("active","spectator")[k],levels,"spectral blocks, error < 1e-10")
    # At s=0 in the one-axis change a wall can be flipped only by
    # the right spectator bond, which tests X on the second wall site.
    bell=np.array([1,0,0,-1])/np.sqrt(2.)
    mate=np.array([0,1,-1,0])/np.sqrt(2.)
    W=np.stack((bell,mate)).T
    assert np.linalg.norm(W.T@prod(Y,I)@W)<1.e-12
    assert np.linalg.norm(W.T@prod(I,X)@W-X)<1.e-12


if __name__=="__main__":
    for n in (2,4,6):
        verify(n,(34,32,-24,48),-13,1)
