"""Local tests for the bounded-gap rotation and allocation of the far cost."""
from itertools import product
import numpy as np
from guards import groups
from spacing import price, params, ground, release
from walks import moves


def check(L):
    # Two adjacent markers. Enumerate arbitrary free bits before and after.
    # Include one shared guard, and use nontrivial next-gap lengths.
    x=set()
    for d in range(-1,L-10):
        e=L-12-d
        if e < -1:
            continue
        def tape(n):
            if n<0:return ["1"]
            return ["1"+"".join(z)+"1" for z in product("01",repeat=n)]
        for a,b in product(tape(d),tape(e)):
            x.add("AAAA"+a+"AAAA"+b)
    x=sorted(x)
    y=set(s for t in x for s in release(t))
    q=list(y)
    for s in q:
        for a,_,_ in moves(s):
            if a not in y:
                q.append(a)
                y.add(a)
    ix={s:i for i,s in enumerate(x)}
    iy={s:i for i,s in enumerate(q)}
    n=2
    _,m,delta,w,h,l=params(n)
    scale={"hop":float(w),"R":float(h),"L":float(l)}
    H=np.eye(len(q),dtype=complex)*float(m+delta)
    V=np.zeros((len(q),len(x)),dtype=complex)
    for i,s in enumerate(x):
        assert ground(s)
        for z in release(s):
            V[iy[z],i]+=1
    for j,s in enumerate(q):
        for z,t,a in moves(s):
            H[iy[z],j]+=scale[t]*a
        assert sorted(ix[z] for z in release(s) if ground(z))==list(np.flatnonzero(V[j]))
    assert np.linalg.norm(H-H.conj().T)==0
    # Restrict the rotation to gaps of at most seven physical sites.
    T=V.copy()
    label=[]
    for i,s in enumerate(q):
        core,other=sorted(groups(s),key=len)[1:]
        ell=(other[0]-core[0])%L
        label.append((core[0],ell))
        if ell>7:
            T[i]=0
    X=-np.linalg.solve(H,T)
    np.testing.assert_allclose(H@X,-T,atol=1.e-12)
    # Compressed second commutator with the full release.
    B=V.T@X+X.conj().T@V+X.conj().T@H@X
    g=price(n,L)[-1]
    diag=[]
    for s in x:
        j=groups(s)[1][0]
        diag.append(-sum(float(g[a-6]) for a in [j,L-j] if a<=7))
    np.testing.assert_allclose(B,np.diag(diag),atol=1.e-12)
    assert all(i[0]==j[0] and i[1]==j[1] for u,v in zip(*np.nonzero(H))
               for i,j in ((label[u],label[v]),))
    print(L,len(x),len(q),"bounded and far releases with all returned entries")


def budgets():
    for N in range(1,33):
        B=N+6
        nu,s,r,g=price(N,2*N+4)
        d=params(N)[2]
        payout=d/8
        for y in (-1,1):
            cost=nu+y*B*r/2
            shift=s-y*r/2
            D=max(B+1,int(2*(abs(cost)+1/payout)/shift)+1)
            assert D*shift/2>abs(cost)+1/payout
            for j in g:
                assert cost+shift*(j+6)-g[j]>=r*abs(j-N)/2
    print("both endpoints of all 32 price budgets checked")


if __name__=="__main__":
    for length in range(11,16):
        check(length)
    budgets()
