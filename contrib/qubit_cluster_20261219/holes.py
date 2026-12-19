"""Particle to hole identities and positive windows for the symmetric gas."""
from itertools import combinations
import numpy as np
from scipy.linalg import eigvalsh


def vectors(L,k):
    return [tuple(int(j in p) for j in range(L)) for p in combinations(range(L),k)]


def block(L,k,weights=None):
    # M = u D + V, shifted by 2 per old particle and by the hole minimum.
    if weights is None:
        w=[1]*(L-1)
        t=[1]*(L-2)
        a=[1]*(L-1)
    else:
        w,t,a=weights
    states=vectors(L,k)
    index={x:i for i,x in enumerate(states)}
    D=np.zeros((len(states),)*2)
    V=np.zeros_like(D)
    for row,x in enumerate(states):
        for i in range(L-1):
            s=x[i:i+2]
            D[row,row]+=w[i]*sum(s)
            V[row,row]-=2*a[i]*np.prod(s)/3
            if s[0]!=s[1]:
                D[index[x[:i]+s[::-1]+x[i+2:]],row]-=w[i]
        for i in range(L-2):
            s=x[i:i+3]
            V[row,row]-=2*t[i]*np.prod(s)/3
            if s in ((1,1,0),(0,1,1)):
                V[index[x[:i]+s[::-1]+x[i+3:]],row]+=t[i]
    return D,V


def physical(M,H,u):
    # Independent matrix before squeezing. N=M-H and L=M+N-1.
    N=M-H
    words=vectors(M,H)
    labels=[tuple(i+j for j,i in enumerate(l for l,b in enumerate(x) if not b)) for x in words]
    index={x:i for i,x in enumerate(labels)}
    A=np.zeros((len(index),)*2)
    for col,x in enumerate(labels):
        A[col,col]=sum({2:-2,3:-2/3}.get(b-a,0) for a,b in zip(x,x[1:]))
        for i in range(N):
            for s in (-2,-1,1,2):
                y=x[:i]+(x[i]+s,)+x[i+1:]
                if y in index:
                    A[index[y],col]+=(-u if abs(s)==1 else 1)
    D,V=block(M,H)
    bnd=[2+(u-4/3)*(x[0]+x[-1])-2/3*(x[0]*x[1]+x[-1]*x[-2]) for x in words]
    rhs=u*D+V+np.diag(bnd)+np.eye(len(words))*(-2*N+(4/3-2*u)*H)
    assert np.max(abs(A-rhs))<1e-12


def spread(L):
    return ([1/(L-1)]*(L-1),[1/(L-2)]*(L-2),[1/(L-1)]*(L-1))


def tests():
    for M in range(3,10):
        for H in range(M+1):
            physical(M,H,1.)
    print("open physical identity through M=9")
    for L in range(3,9):
        a=[eigvalsh(-V,D)[-1] for D,V in
            (block(L,k,spread(L)) for k in range(2,L+1))]
        print("uniform",L,np.round(a,8))


if __name__=="__main__":
    tests()
