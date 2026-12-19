"""Project physical XY on same-group bonds, then compare ground-space spectra."""
import numpy as np
from itertools import product
from contact import X,Z,p,both
from spectrum import dense

Y=1j*X@Z
hx=np.array([[1,1],[1,-1]])/np.sqrt(2)
hy=np.diag([1,1j])@hx
q=np.kron(hx,hy)@p
I=np.eye(2)


def edges():
    for U,j,S in [(p,0,Y),(p,1,X),(q,0,Y),(q,1,X)]:
        O=both(I,S) if j else both(S,I)
        assert np.max(abs(U.T.conj()@O@U))<1.e-14
    D=(np.eye(4)+both(X,Y))/2
    assert np.max(abs(D@q))<1.e-14
    for B in [both(D,I)+both(I,(np.eye(4)+both(Z,Z))/2),
              both((np.eye(4)+both(Z,Z))/2,I)+both(I,D)]:
        assert abs(np.linalg.eigvalsh(B)[0]-1+np.sqrt(.5))<1.e-14


def edge(n,i):
    # Little-endian data. Bit i-1 carries X and i carries Y.
    return -both(*[X if k==i-1 else Y if k==i else I for k in reversed(range(n))])


def test(n,w,g,m):
    H=dense(n,w,g,m)
    d=2**n
    e,V=np.linalg.eigh(H)
    assert np.ptp(e[:d])<1.e-10
    G=V[:,:d].reshape(n+1,2,d,d)
    rho=[sum(U.T@U for U in P) for P in G]
    prob=np.array([R.trace()/d for R in rho])
    err=max(np.max(abs(R-I0*np.eye(d))) for R,I0 in zip(rho,prob))
    assert err<1.e-11
    M=np.zeros((d,d),dtype=complex)
    for i in range(1,n):
        F=edge(n,i)
        for j in range(n+1):
            if i!=j:
                M+=sum(U.T@F@U for U in G[j])
    lev=np.linalg.eigvalsh(M)
    B=np.diag(1-prob[1:n],1)
    sv=np.linalg.eigvalsh(1j*(B-B.T))[n//2:]
    target=sorted(sum(a*b for a,b in zip(s,sv))
                  for s in product((-1,1),repeat=n//2))
    err=max(err,np.max(abs(lev-np.repeat(target,2**(n//2)))))
    assert err<1.e-10
    gap=lev[2**(n//2)]-lev[0]
    bound=2*w/(n*(abs(m)+w))
    assert gap>=bound-1.e-12
    print(n,w,g,m,2**(n//2),"%.7f %.7f %.1e"%(gap,bound,err))


if __name__=="__main__":
    edges()
    print("n w g m multiplicity gap lower_bound error")
    for n in (2,4,6):
        for w,g,m in [(1,1,0),(1,1,-1),(2,1,1),(1,2,-1)]:
            test(n,w,g,m)
