"""Full finite-tape terminal span test, in the prefix gauge."""
from functools import reduce
import numpy as np
from reader import I,X,Y,Z,kron
from turns import setup


def terms(n):
    g=[reduce(kron,[X]+[Z]*j+[A]+[I]*(n-j-1)) for j in range(n) for A in (X,Y)]
    return g,reduce(kron,[X]+[I]*n),reduce(kron,[Y]+[Z]*n)


def leg(n,h,k,m=220):
    _,_,a,b=setup(h,k)
    g,D,E=terms(n)
    d=len(D)
    U=np.eye(d)
    H=np.eye((n+1)*d,dtype=complex)*m
    pos=[slice(j*d,(j+1)*d) for j in range(n+1)]
    for i in range(n):
        A,B=pos[i:i+2]
        H[A,A]-=g[2*i]
        H[B,B]+=2*g[2*i+1]
        H[A,B]=H[B,A]=-3*U+5*g[2*i]+2*g[2*i+1]
    H[pos[0],pos[0]]+=a*U+h*D
    H[pos[-1],pos[-1]]+=b*U+k*E
    return H,pos


def residual(n,h,k):
    # At m=40 the positive path inverse magnifies the two-turn term.
    H,pos=leg(n,h,k,40)
    assert np.linalg.eigvalsh(H).min()>1.
    G=np.linalg.inv(H)
    g,D,E=terms(n)
    U=np.eye(len(D))
    simple=[a@b for a in [U,D,E] for b in [U]+g]
    extra=[D@E@g[i]@g[j] for i in range(len(g)) for j in range(i)]
    def dist(A,span):
        return np.linalg.norm(A-sum(np.vdot(B,A).real/len(D)*B for B in span))
    for j in (0,-1):
        A=G[pos[j],pos[j]]
        err=dist(A,simple)
        full=dist(A,simple+extra)
        assert full<1.e-14
        if h*k==0:
            assert err<1.e-14
        elif n<=2:
            assert err>1.e-13
        print(n,h,k,j,"<1e-14" if err<1.e-14 else f"{err:.4g}","<1e-14")


if __name__=="__main__":
    print("n h k end simple_residual extended_residual")
    for n in range(1,4):
        for h,k in ((0,0),(2,0),(0,-3),(2,-3)):
            residual(n,h,k)
