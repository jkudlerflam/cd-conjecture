"""Relative hole block at finite cutoff, integer verification of a trimer trial."""
from itertools import product,accumulate
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh


def rows(k,n):
    points=[d for d in product(range(1,n+1),repeat=k-1) if sum(d)<=n]
    index={d:i for i,d in enumerate(points)}
    W={(m,r):[[],[]] for m in range(2) for r in (-1,0,1)}
    for i,d in enumerate(points):
        pos=list(accumulate((0,)+d))
        for m in (0,1):
            for j in range(k-m):
                if m and d[j]!=1:
                    continue
                for s in (-1,1):
                    a=[x+s*(j<=l<=j+m) for l,x in enumerate(pos)]
                    t=tuple(y-x for x,y in zip(a,a[1:]))
                    if t not in index:
                        continue
                    r,c=W[m,a[0]]
                    r.append(i)
                    c.append(index[t])
    size=(len(points),)*2
    U={p:sp.csr_matrix((np.ones(len(r)),(r,c)),shape=size) for p,(r,c) in W.items()}
    v=[d.count(1)+sum(a==b==1 for a,b in zip(d,d[1:])) for d in points]
    return points,U,sp.diags(np.asarray(v,dtype=float))


def form(values):
    # Exact numerator in units 1/(3*10^7), with phase at the middle hole.
    num=6824099
    den=10**7
    loss=0
    for (i,j),v in values.items():
        diagonal=18*num-2*den*((i==1)+(j==1)+(i==j==1))
        loss+=diagonal*v*v
        for d in (-1,1):
            loss-=3*num*v*(values.get((i+d,j),0)+values.get((i,j+d),0))
            loss+=3*num*v*values.get((i+d,j-d),0)
            if i==1:
                loss-=3*den*v*values.get((i,j+d),0)
            if j==1:
                loss-=3*den*v*values.get((i+d,j),0)
    return loss,3*den*sum(x*x for x in values.values())


if __name__=="__main__":
    pts,U,v=rows(3,48)
    a,b=[U[m,0]-U[m,1]-U[m,-1] for m in (0,1)]
    D=6*sp.eye(len(pts))-a
    G=2*v/3-b
    _,x=eigsh(G,k=1,M=D,which="LA",tol=1e-12,v0=np.cos(np.arange(len(pts))))
    # Search used a phase at the first hole. Convert to the middle one.
    y=x[:,0]/x[0,0]
    vals={p:int(round(z*10**9))*(-1)**p[0] for p,z in zip(pts,y)}
    A,B=form(vals)
    assert A*10**7< -B
    print(len(pts),"gap points, normalized energy < -1e-7 at u=0.6824099")
