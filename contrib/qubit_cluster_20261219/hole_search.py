"""Optional discovery of a rational telescoping correction. Not needed to check it."""
import sys
import numpy as np
from itertools import combinations_with_replacement
import scipy.sparse as sp
from holes import vectors, block, spread


def keys(n):
    return [pair for k in range(1,n+1)
            for pair in combinations_with_replacement(vectors(n,k),2)
            if k>1 or pair[0]!=pair[1]]


def indices(x,y):
    for sign,p,q in [(1,x[:-1],y[:-1]),(-1,x[1:],y[1:])]:
        if sum(p)!=sum(q) or not any(p):
            continue
        if p==q and sum(p)==1:
            for r in vectors(len(p),1):
                if r!=p:
                    yield -sign,tuple(sorted((p,r),reverse=True))
        else:
            yield sign,(p,q)


def search(n):
    import clarabel
    terms=keys(n-1)
    cols={t:1+i for i,t in enumerate(terms)}
    m=len(terms)+1
    c=np.zeros(m)
    c[0]=1
    b=[]
    I,J,W=[],[],[]
    cones=[]
    for k in range(1,n+1):
        D,V=block(n,k,spread(n))
        basis=vectors(n,k)
        if k==1:
            basis=basis[:-1]
        cones.append(clarabel.PSDTriangleConeT(len(basis)))
        for j,y in enumerate(basis):
            for i,x in enumerate(basis[:j+1]):
                a=1 if i==j else 2**.5
                r=len(b)
                b.append(V[i,j]*a)
                if D[i,j]:
                    I.append(r)
                    J.append(0)
                    W.append(-D[i,j]*a)
                for s,t in indices(x,y):
                    I.append(r)
                    J.append(cols[t])
                    W.append(-s*a)
    Z=sp.csc_matrix((W,(I,J)),shape=(len(b),m))
    settings=clarabel.DefaultSettings()
    settings.verbose=False
    settings.max_threads=1
    q=clarabel.DefaultSolver(sp.csc_matrix((m,m)),c,Z,np.array(b),cones,settings).solve()
    print(n,q.status,q.x[0],flush=True)
    return np.asarray(q.x)


if __name__=="__main__":
    for k in map(int,sys.argv[1:]):
        x=search(k)
        print("scale",np.max(abs(x[1:])),flush=True)
        if k==8:
            np.savetxt("hole_gradient.txt",np.rint(x[1:]*10**8).astype(int),fmt="%d")
