"""Test the enlarged ground frame and the two turns directly on small tapes."""
from functools import reduce
import numpy as np


def check(n,h,a,m):
    I=np.eye(2)
    X=I[::-1]
    Z=np.diag([1.,-1.])
    Y=1j*X@Z
    prod=lambda *xs:reduce(np.kron,xs)
    c=np.cos(np.pi/(n+2))
    psi=(-1.)**np.arange(n+1)*np.sqrt(2/(n+2))*np.sin(np.pi*np.arange(1,n+2)/(n+2))
    s=np.diag(1/np.sqrt([a+m,a-m]))
    O=2*c*s@h@s
    assert np.linalg.norm(O.T@O-I)<1.e-12
    z=np.eye(2**n)
    t=2*len(z)
    K=np.kron(np.eye(n+1),prod(m*Z,z))
    U=[np.eye(t)]
    alpha=[prod(*([Z]*j+[X]+[I]*(n-1-j))) for j in range(n)]
    axes=[prod(Z,z)]+[prod(X,r) for r in alpha]
    for i,r in enumerate(alpha):
        def rep(M):
            return np.block([[M[0,0]*z,M[0,1]*r],[M[1,0]*r,M[1,1]*z]])
        U.append(rep(O)@U[-1])
        J=slice(i*t,(i+1)*t)
        L=slice((i+1)*t,(i+2)*t)
        K[L,J]=rep(h)
        K[J,L]=rep(h.T)
    avg=sum(x*x*u.T@axes[0]@u for x,u in zip(psi,U))
    W=np.vstack([x*prod(s,z)@u for x,u in zip(psi,U)])
    vals,V=np.linalg.eigh(W.T@W)
    W=W@(V/np.sqrt(vals))@V.T
    assert np.linalg.norm(W.T@W-np.eye(t))<1.e-11
    assert np.linalg.norm(K@W+a*W)<1.e-11
    E=np.linalg.eigvalsh(K)
    assert abs(E[0]+a)<1.e-11 and abs(E[t-1]+a)<1.e-11
    bound=(a-abs(m))*(1-np.cos(2*np.pi/(n+2))/c)
    assert E[t]+a>=bound-1.e-11
    fac=np.sqrt((a*a-m*m)/(a*a-m*m*np.linalg.norm(avg)**2/t))
    for j,T in ((0,prod(Y,z)),(n,prod(X,prod(*[Z]*n)))):
        Q=W[j*t:(j+1)*t]
        turn=psi[j]**2*np.linalg.det(O)**j*fac*T
        assert np.linalg.norm(Q.T@T@Q-turn)<1.e-11
        P=Q.T@Q
        assert np.linalg.norm(P-sum((P*A).sum()*A/t for A in [np.eye(t)]+axes))<1.e-11
    print(n,"bits, multiplicity",t,"gap %.8f lower bound %.8f"%(E[t]+a,bound))


if __name__=="__main__":
    check(4,np.array([[3,2],[-2,4]]),7,-1)
    for n in (3,4,5):
        m=1/(2*(n+2))
        S=np.diag(np.sqrt([1+m,1-m]))
        for b in (1,-1):
            O=np.array([[1,-1],[b,b]])/np.sqrt(2)
            check(n,S@O@S/(2*np.cos(np.pi/(n+2))),1,m)
