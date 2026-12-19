"""Construct positive current speeds for the direct moment constraints (7)."""
import numpy as np
from numpy.linalg import inv, eigh, eigvalsh, norm
from scipy.optimize import brentq


def root(A):
    x,Q=eigh(A)
    assert min(x)>0
    return (Q*np.sqrt(x))@Q.T


def factors(A,U,C):
    a=inv(root(A))
    P=a@U@a
    R=a@C@a
    D=inv(P)
    S=root(R)
    return D,R,S,S-D


def realization(A,U,C,tol=1.e-9):
    """Apply the proof with absolute tolerance for well-scaled synthetic tests."""
    D,R,S,K=factors(A,U,C)
    r=len(A)
    k,Q=eigh(K)
    if min(k)<-tol:
        return None
    live=Q[:,k>tol]
    if norm(live.T@S@Q[:,k<=tol])>tol:
        return None
    n=live.shape[1]
    M=R-D@D
    if n==0:
        return root(A)@eigh(D)[1],1/eigvalsh(D)
    if r==n==2 and np.linalg.det(M)<-tol:
        d,B=eigh(D)
        def mat(s):
            return (B.T@M@B)/(d[:,None]+d[None,:]+s)
        top=1.
        while np.linalg.det(mat(top))>=0:
            top*=2
        s=brentq(lambda a:np.linalg.det(mat(a)),0,top,xtol=1.e-14)
        E=B@mat(s)@B.T
        assert s>np.trace(E)
        T=D+E
        n=1
    else:
        eps=min(.5,min(k[k>tol])/(2*max(eigvalsh(S))))
        T=D+live@(live.T@(K-eps*S)@live)@live.T
    z,H=eigh(R-T@T)
    W=H[:,-n:]*np.sqrt(z[-n:])
    J=np.linalg.pinv(W)
    B=inv(J@(T-D)@J.T)
    Y=np.block([[T,W],[W.T,B]])
    y,H=eigh(Y)
    assert min(y)>0
    return root(A)@H[:r,:],1/y


def moments(F,v):
    return tuple((F*v**p)@F.T for p in [0,1,-2])


def check(A,U,C,count=None):
    F,v=realization(A,U,C)
    if count is not None:
        assert len(v)==count
    assert len(v)<=2*len(A) and min(v)>0
    for x,y in zip(moments(F,v),(A,U,C)):
        np.testing.assert_allclose(x,y,rtol=5.e-8,atol=5.e-8)


if __name__=="__main__":
    rng=np.random.default_rng(438117)
    for r in range(1,7):
        for n in (r, r+1 if r<=2 else 4*r, 2*r, 3*r):
            for i in range(10):
                F=np.column_stack((np.eye(r),.4*rng.normal(size=(r,n-r))))
                v=np.exp(rng.uniform(-.8,.8,size=n))
                check(*moments(F,v),count=r if r==n else None)
    print("240 generated triples reconstructed with at most twice the probe rank")
    I=np.eye(2)
    D=np.diag([1.,3.])
    U=inv(D)
    K=np.diag([0.,.5])
    check(I,U,D@D,2)
    check(I,U,(D+K)@(D+K),3)
    E=np.ones((2,2))*.25
    S=D+E
    assert realization(I,U,S@S) is None
    assert realization(I,U,D@D*.95) is None
    check(I,U,S@S+.7*E,3)
    check(I,U,D@D+E,4)
    check(I,U,D@D+I,4)
    print("both obstructions, all four minima, including singular M with full-rank K")
