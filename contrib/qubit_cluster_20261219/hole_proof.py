"""Check the eight-site local identity with integers only. No optimizer required."""
from itertools import product
from math import lcm
from pathlib import Path


L=8
q=10**8
Q=lcm(q,200*(L-1),3*(L-1),3*(L-2))


def words(n,k):
    return [x for x in product([1,0],repeat=n) if sum(x)==k]


def correction():
    entries=iter(map(int,Path(__file__).with_name("hole_gradient.txt").read_text().split()))
    X={}
    for k in range(1,L):
        basis=words(L-1,k)
        for i,x in enumerate(basis):
            for y in basis[i:]:
                if k==1 and x==y:
                    continue
                X[x,y]=X[y,x]=next(entries)*(Q//q)
        if k==1:
            for x in basis:
                X[x,x]=-sum(X[x,y] for y in basis if y!=x)
    assert next(entries,None) is None
    return X


def check(X,k):
    basis=words(L,k)
    M=[]
    for x in basis:
        row=[]
        for y in basis:
            v=0
            if x==y:
                v+=sum(a+b for a,b in zip(x,x[1:]))*139*(Q//(200*(L-1)))
                v-=sum(a*b for a,b in zip(x,x[1:]))*2*(Q//(3*(L-1)))
                v-=sum(a*b*c for a,b,c in zip(x,x[1:],x[2:]))*2*(Q//(3*(L-2)))
            else:
                changes=[i for i in range(L) if x[i]!=y[i]]
                if len(changes)==2:
                    i,j=changes
                    if j-i==1:
                        v-=139*(Q//(200*(L-1)))
                    if j-i==2 and x[i+1]:
                        v+=Q//(L-2)
            if x[-1]==y[-1]:
                v+=X.get((x[:-1],y[:-1]),0)
            if x[0]==y[0]:
                v-=X.get((x[1:],y[1:]),0)
            row.append(v)
        M.append(row)
    assert M==list(map(list,zip(*M)))
    if k<2:
        assert all(sum(row)==0 for row in M)
        M=[row[:-1] for row in M[:-1]]
    # Bareiss. The successive unpivoted diagonal pivots are leading minors.
    n=len(M)
    prev=1
    for a in range(n):
        z=M[a][a]
        assert z>0,(k,a,z)
        for j in range(a+1,n):
            for l in range(j,n):
                t=z*M[j][l]-M[j][a]*M[a][l]
                assert t%prev==0
                M[j][l]=M[l][j]=t//prev
        prev=z
    print(k,"holes, dimension",len(basis),"positive leading minors",n)


if __name__=="__main__":
    X=correction()
    for k in range(L+1):
        check(X,k)
