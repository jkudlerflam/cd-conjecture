"""The first unwanted four-bit matrix entry, over the rationals."""
from scipy.sparse import csc_matrix
from scipy.sparse.csgraph import connected_components
import numpy as np
from flint import fmpq, fmpq_mat
from collision import one, double


def integer(M):
    W=csc_matrix(M)
    assert np.all(W.data==W.data.real.astype(int))
    return [(int(i),int(j),int(a.real)) for i,j,a in zip(*triples(W))]


def triples(M):
    U=M.tocoo()
    return U.row,U.col,U.data


def system(M,V):
    edges=integer(V)
    blocks=[]
    U=csc_matrix(M)
    count,labels=connected_components(U,directed=False)
    for k in range(count):
        ix=np.nonzero(labels==k)[0]
        A=U[ix,:][:,ix].toarray()
        assert np.all(A==A.real.astype(int)) and np.array_equal(A,A.T)
        B=fmpq_mat(A.real.astype(int).tolist())
        blocks.append((ix,B.inv()))
    def solve(X):
        series=[]
        for j,q in enumerate(X):
            r=q.copy()
            if j:
                for i,k,a in edges:
                    r[i]-=a*series[-1][k]
            v=r.copy()
            for ix,C in blocks:
                y=C*fmpq_mat([[r[k]] for k in ix])
                for j0,k in enumerate(ix):
                    v[k]=y[j0,0]
            series.append(v)
        return series
    return solve


def run():
    n=4
    d=1<<n
    R,L=one(n,False,0),one(n,True,0)
    D,F,add=double(n,R,L)
    solve=system(D,F)
    def to_pair(leg,j,side):
        single=system(*leg)
        def apply(s,q,x):
            start=[[fmpq(0)]*len(leg[0]) for _ in range(5)]
            start[0][(2*j+s)*d+x]=1
            X=single(start)
            M=integer(add(q,side))
            return embed(X,M)
        def embed(X,M):
            W=[[fmpq(0)]*D.shape[0] for _ in X]
            for i,k,a in M:
                for j,v in enumerate(X):
                    W[j][i]+=a*v[k]
            return W
        return apply
    r,l=to_pair(R,0,True),to_pair(L,n,False)
    coeff=fmpq(0)
    for a in (0,1):
        for b in (0,1):
            def launch(x):
                return [[s+t for s,t in zip(v,w)] for v,w in zip(r(a,b,x),l(b,a,x))]
            bra=launch(d-1)
            ket=solve(launch(0))
            coeff-=sum(sum(q*p for q,p in zip(v,w)) for v,w in zip(bra,ket[::-1]))/4
    assert coeff>0 or coeff<0
    print("four-bit all-flip coefficient",coeff)
    print("numerical value %.12g"%(int(coeff.p)/int(coeff.q)))


if __name__=="__main__":
    run()
