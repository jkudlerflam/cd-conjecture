"""Test the earlier spectator gap on full one-path matrices."""
from functools import reduce
import numpy as np
from ten import H,Q,M

I=np.eye(2)
X=I[::-1]
Z=np.diag([1.,-1.])
Y=1j*X@Z
kron=np.kron
prod=lambda *parts:reduce(kron,parts)


def test(n):
    dim=2**(n+1)
    u,v,w,r=np.array(H,dtype=float)/Q
    a=[prod(X,*([Z]*j+[X]+[I]*(n-j-1))) for j in range(n)]
    B=[prod(Z,*([Z]*j+[Y]+[I]*(n-j-1))) for j in range(n)]
    P=prod(Z,*([Z]*n))
    mass=prod(Z,*([I]*n))
    S=[(1j*B[j]@B[j+1]) for j in range(n-1)]
    cuts=[slice(k*dim,(k+1)*dim) for k in range(n+1)]
    d=dim*(n+1)
    walk=kron(np.eye(n+1),M/Q*mass)
    spectator=np.zeros((d,d),complex)
    probe=np.zeros((d,d),complex)
    for j,U in enumerate(cuts):
        spectator[U,U]=sum(s for k,s in enumerate(S,1) if k!=j)
        probe[U,U]=.45*np.sin(1.7*j+.3)*np.eye(dim)
        if j==0:
            probe[U,U]+=prod(Y,*([I]*n))
        if j==n:
            probe[U,U]-=.72*prod(X,*([Z]*n))
        if j:
            V=cuts[j-1]
            g=a[j-1][:dim//2,dim//2:]
            F=np.block([[u*np.eye(dim//2),v*g],[w*g,r*np.eye(dim//2)]])
            walk[U,V]=F
            walk[V,U]=F.T
    E,T=np.linalg.eigh(walk)
    size=2**n
    W=T[:,:size]
    assert E[size]>E[0]+1e-6 and E[size-1]<E[0]+1e-10
    e,C=np.linalg.eigh(W.T@spectator@W)
    k=2**(n//2)
    assert e[k]>e[0]+1e-6 and e[k-1]<e[0]+1e-10
    ground=W@C[:,:k]
    O=1j*P@B[-1]
    for op in (O,B[0]):
        z=np.vstack([op@ground[V] for V in cuts])
        assert np.linalg.norm(ground.conj().T@z)<1e-9
        assert np.linalg.norm(walk@z-E[0]*z)<1e-9
    excited=T[:,size:]/np.sqrt(E[size:]-E[0])
    def scalar(G):
        return np.linalg.norm(G-np.trace(G)*np.eye(k)/k)<1.e-8
    s=excited.T@spectator@ground
    f=excited.T@probe@ground
    assert scalar(s.conj().T@s)
    assert scalar(f.conj().T@s+s.conj().T@f)
    assert scalar(f.conj().T@f)
    print(n,size,k,"gap %.8f"%(e[k]-e[0]),"errors < 1e-8")


if __name__=="__main__":
    for n in (2,4,6):
        test(n)
