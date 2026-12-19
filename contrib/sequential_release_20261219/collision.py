"""Fourth-order shared tape return in the physical bit basis, before any gauge."""
from check import edge
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.linalg import splu
import numpy as np


def one(n,left,h):
    H,V=edge.leg(n,left)
    i,j=np.indices(H.shape)
    turn=(i//(2<<n))==(j//(2<<n))
    return H+h*V*turn,V*(~turn)


def double(n,R,L):
    # R is the head from the left, in increasing position order.
    d=1<<n
    states=[(2*i+a,2*j+b) for i in range(n+1) for j in range(i+1,n+1)
            for a in range(2) for b in range(2)]
    index={s:k for k,s in enumerate(states)}
    def matrix(A,B):
        row=[]
        col=[]
        val=[]
        for p,(a,b) in enumerate(states):
            for side,(H,u) in enumerate(((A,a),(B,b))):
                dest,bit=np.nonzero(H[:,u*d:(u+1)*d])
                for k,x in zip(dest,bit):
                    v,y=divmod(k,d)
                    target=(a,v) if side else (v,b)
                    if target in index:
                        row.append(index[target]*d+y)
                        col.append(p*d+x)
                        val.append(H[k,u*d+x])
        size=len(states)*d
        M=csc_matrix((val,(row,col)),shape=(size,size))
        assert not (M-M.getH()).nnz
        return M
    def add(s,right):
        # Insert L at n if right, else R at zero.
        src=[]
        dst=[]
        for u in range(2*(n+1)):
            key=(u,2*n+s) if right else (s,u)
            if key in index:
                for bit in range(d):
                    src.append(u*d+bit)
                    dst.append(index[key]*d+bit)
        return csr_matrix((np.ones(len(src)),(dst,src)),shape=(d*len(index),2*(n+1)*d))
    return matrix(R[0],L[0]),matrix(R[1],L[1]),add


def series(M,V,X):
    solve=splu(csc_matrix(M)).solve
    out=[solve(X[0])]
    for q in X[1:]:
        out.append(solve(q-V@out[-1]))
    return out


def check(n,h=.37,depth=4):
    d=1<<n
    R=one(n,False,h)
    L=one(n,True,h)
    D,F,add=double(n,R,L)
    def start(leg,j,s):
        X=np.zeros((2*(n+1)*d,d),complex)
        i=(2*j+s)*d
        X[i:i+d]=np.eye(d)
        return series(*leg,[X]+[np.zeros_like(X)]*depth)
    Y=np.zeros((depth+1,d,d),complex)
    for a in (0,1):
        for b in (0,1):
            r,l=start(R,0,a),start(L,n,b)
            X=[add(b,True)@x+add(a,False)@y for x,y in zip(r,l)]
            Z=series(D,F,X)
            for p in range(depth+1):
                Y[p]-=.25*sum(X[i].conj().T@Z[p-i] for i in range(p+1))
    error=[]
    for B in Y:
        assert np.max(abs(B-B.conj().T))<1.e-14
        error.append(np.max(abs(B-np.trace(B)*np.eye(d)/d)))
    assert max(error[:4])<1.e-14
    print(n,"bits, maximum nonscalar entry at orders 0 to 4",*[f"{x:.3g}" for x in error])


if __name__=="__main__":
    for n in (2,3,4,5):
        check(n)
