"""Double-sided sources at a rank-one allowed dimer, on all possible high runs."""
import numpy as np
from functools import reduce

I=np.eye(2)
A,B=I
plus,minus=np.array([[1,1],[1,-1]])/np.sqrt(2.)


def kron(*a):
    return reduce(np.kron,a)


def pad(n,j,O):
    return kron(np.eye(2**j),O,np.eye(2**(n-j-2)))


def test(w,g):
    e=A
    f=np.array([w,g],float)/np.hypot(w,g)
    d=kron(e,f)
    P=np.eye(4)-np.outer(d,d)
    T=np.linalg.inv(np.stack([e,f],axis=1))
    V=P@np.stack([kron(e,e)+kron(f,f),kron(f,e)],axis=1)@T
    W=P@np.stack([np.zeros(4),kron(f,e)],axis=1)@T
    R=np.zeros((4,4))
    for i in (0,1):
        for j in (0,1):
            R[2*j+i,2*i+j]=-w*(-1)**j if i==0 else -w
            R[2*(1-j)+1-i,2*i+j]=g if i==0 else -g*(-1)**j
    assert np.linalg.norm(kron(plus,I)@R@kron(f,plus))<1.e-12
    assert np.linalg.norm(kron(I,plus)@R.T@kron(plus,e))<1.e-12

    def carrier(k):
        return [np.eye(1),I,d[:,None]][k]
    for n in range(2,6):
        D=sum(pad(n,i,P) for i in range(n-1))
        G=D if n==2 else np.linalg.inv(D)
        cols=[]
        blocked=[]
        for l in range(3):
            r=n-1-l
            if not 0<=r<=2:
                continue
            initial=kron(carrier(l),carrier(r))
            block=np.zeros((n-1,2**n,initial.shape[1]))
            if l>0:
                block[l-1]=kron(np.eye(2**(l-1)),V,np.eye(2**r))@initial
            if r>0:
                block[l]=kron(np.eye(2**l),W,np.eye(2**(r-1)))@initial
            cols.append(block)
            blocked.extend([l>0 and r>0]*initial.shape[1])
        b=np.concatenate(cols,axis=2)
        F=b.sum(axis=0)
        C=sum(v.T@v for v in b)-F.T@G@F
        allowed=~np.array(blocked)
        assert np.linalg.norm(C[allowed])<1.e-11
        if any(blocked):
            bad=C[np.ix_(blocked,blocked)]
            assert np.linalg.eigvalsh(bad).min()>1.e-5
    print("hops",w,g,"guard columns zero, blocked dimensions 0 4 4 1 correct")


if __name__=="__main__":
    for w,g in [(1,1),(1,2),(2,1),(4,3),(0,1)]:
        test(w,g)
