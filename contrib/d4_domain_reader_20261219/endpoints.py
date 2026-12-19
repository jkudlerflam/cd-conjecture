"""Exact integer endpoint moments, tested on physical paths rather than Clifford data."""
from spectrum import dense
import numpy as np


def moments(n,w,g,m):
    h=dense(n,w,g,m).astype(np.int64)
    d=2**n
    X=np.eye(len(h),d,dtype=np.int64)
    fixed=not m and w==g
    start=None
    for k in range(2*n+5):
        Y=X[-2*d:-d].T
        if k<n:
            assert not np.any(Y)
        elif k==n:
            start=Y.copy()
        else:
            if fixed:
                assert np.array_equal(Y*start[0,0],start*Y[0,0])
            if k==n+(1 if m else 2):
                assert fixed==np.array_equal(Y*start[0,0],start*Y[0,0])
        X=h@X
    return start


def test(n,w,g,m):
    H=dense(n,w,g,m)
    d=2**n
    moments(n,w,g,m)
    Q=[]
    for z in (6.,7.,8.):
        A=np.linalg.solve(z*np.eye(len(H))-H,np.eye(len(H),d))[-2*d:-d].T
        Q.append(A*np.sqrt(d)/np.linalg.norm(A))
    err=max(np.max(abs(A@A.T-np.eye(d))) for A in Q)
    assert err<1.e-10
    change=np.max(abs(Q[0]-Q[1]))
    assert (change<1.e-10)==(not m and w==g)
    B=Q[0]@Q[1].T
    C=Q[0]@Q[2].T
    print(n,w,g,m,"%.2e %.2e %.2e"%(err,change,np.max(abs(B@C-C@B))))


if __name__=="__main__":
    print("n w g m orthogonality change commutator")
    for w,g,m in [(1,1,0),(1,1,-1),(2,1,0)]:
        for n in range(2,6):
            test(n,w,g,m)
