"""Exterior bit directions in the ground data coordinates."""
from functools import reduce
import numpy as np
from flint import ctx
from cross import path,frame,col,intervals
from signed import resolvent,params


def exterior(n,h,m,field,z):
    rev=path(n,h,m,field,True)
    D,A,V=rev[0]
    history=[]
    p=2*A(z)/D.derivative()(z)
    assert p>0
    frame(n,h,z,rev,[v(z)/A(z) for v in V],history=history)
    assert len(history)==n+1 and (p*sum(q for q,T in history)-1).contains(0)
    def data(index,skip):
        return col([p*sum(q*T[index,j] for l,(q,T) in enumerate(history) if l!=skip)
                    for j in range(1,n+1)])
    return data(n,n),data(1,0)


def verify(n,h,m,field):
    I=np.eye(2)
    X=I[::-1]
    Z=np.diag([1.,-1.])
    Y=1j*X@Z
    kron=lambda *xs:reduce(np.kron,xs)
    q=2**n
    P=kron(*([Z]*n))
    d=np.eye(q)
    alpha=[kron(*([Z]*j+[X]+[I]*(n-j-1))) for j in range(n)]
    H=np.zeros(((n+1)*2*q,)*2)
    G=[slice(j*2*q,(j+1)*2*q) for j in range(n+1)]
    u,v,w,r=h
    for j,J in enumerate(G):
        H[J,J]=kron(m*Z+field*(2*j-n)*I,d)
        if j>0:
            a=alpha[j-1]
            H[J,G[j-1]]=np.block([[u*d,v*a],[w*a,r*d]])
            H[G[j-1],J]=H[J,G[j-1]].T
    E,T=np.linalg.eigh(H)
    W=T[:,:q]@T[:q,:q].T
    W/=np.linalg.norm(W[:,0])
    assert np.max(abs(W.T@W-d))<1.e-10
    L=np.zeros((q,q),complex)
    R=np.zeros((q,q),complex)
    for j,J in enumerate(G):
        if j<n:
            L+=W[J].T@kron(I,*([I]*(n-1)),Y)@W[J]
        if j:
            R+=W[J].T@kron(-Z,X,*([I]*(n-1)))@W[J]
    z=intervals(path(n,h,m,field)[-1][0])[0]
    left,right=exterior(n,h,m,field,z)
    def spin(t):
        return sum(float(x)*y for x,y in zip(t.entries(),alpha))
    assert abs(float(z)-E[0])<1.e-10
    assert np.max(abs(L-1j*spin(left)@P))<1.e-10
    assert np.max(abs(R+spin(right)))<1.e-10
    print(n,"exterior norms %.9g %.9g"%(np.linalg.norm(L)/np.sqrt(q),
                                       np.linalg.norm(R)/np.sqrt(q)))


if __name__=="__main__":
    ctx.prec=640
    pp,qp=params()
    g=resolvent(0,0)[1]
    slope=2*sum(x*y for x,y in zip(g,qp))
    assert not slope.contains(0)
    print("source slope",slope.str(14))
    for n in (2,4,6):
        verify(n,(34,32,-24,48),-13,1)
