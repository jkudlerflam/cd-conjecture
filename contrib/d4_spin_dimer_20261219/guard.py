"""Two simultaneous endpoint turns and the loss of bulk directions."""
from functools import reduce
import numpy as np

I=np.eye(2,dtype=complex)
X=I[::-1]
Z=np.diag([1.,-1.])
Y=1j*X@Z


def kron(*a):
    return reduce(np.kron,a)


def test():
    plus=np.array([1,1])/np.sqrt(2.)
    F=np.diag([1,1j])
    y=F@plus
    left=y.conj()
    right=plus
    guard=kron(y,plus)
    R=np.zeros((4,4))
    for i in (0,1):
        for j in (0,1):
            R[2*j+i,2*i+j]=-(-1)**j if i==0 else -1
            R[2*(1-j)+1-i,2*i+j]=1 if i==0 else -(-1)**j
    assert np.linalg.matrix_rank(R)==2
    assert np.linalg.norm(R@kron(plus,right))<1.e-13
    assert np.linalg.norm(R.T@kron(left,y))<1.e-13
    P=(np.eye(4)-kron(Y,X))/2
    assert np.linalg.norm(P@guard)<1.e-13
    U=kron(I,F,guard[:,None])
    V=kron(guard[:,None],F,I)
    W=np.column_stack([kron(P,I,I)@U,kron(I,Y,X,I)@kron(I,I,P)@V])/2
    G=W.conj().T@W
    l=np.vstack((kron(I,left[:,None]),np.zeros((4,2))))
    r=np.vstack((np.zeros((4,2)),kron(right[:,None],I)))
    assert np.linalg.norm(G@l-l@(I-Y)/8)<1.e-13
    assert np.linalg.norm(G@r-r@(I-X)/8)<1.e-13
    print("hop rank 2, dimer releases zero, both guarded turns correct")


def collapse(n):
    # Gauge with parity on all data bits before an A.
    d=2**(n+1)
    D=np.eye(d)
    x=kron(X,np.eye(2**n))
    y=kron(Y,*([Z]*n))
    gamma=[kron(X,*([Z]*j),X,np.eye(2**(n-1-j))) for j in range(n)]
    def mat(g):
        return np.column_stack([a.flatten() for a in (D,g,x,x@g,y,y@g)])
    for side in (0,1):
        seq=gamma if side==0 else gamma[::-1]
        G=np.linalg.inv(7*D-.21*(x if side==0 else y))
        for j,g in enumerate(seq):
            R=g-D
            near=(y if side==0 else x) if j==n-1 else 0
            G=np.linalg.inv(7*D-.21*near-R@G@R)
            B=mat(g)
            A=G.flatten()
            assert np.linalg.norm(A-B@(B.conj().T@A/d))<1.e-11
    print("n",n,"both terminal inverses in six-dimensional spans")


if __name__=="__main__":
    test()
    for n in range(1,6):
        collapse(n)
