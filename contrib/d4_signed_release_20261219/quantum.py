"""Check the complete one-tape sixth-order return against physical words."""
from itertools import product, combinations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from release import component, moves, transitions, permitted, params, residual
from double import double
from passage import graph


def physical(n,h):
    data,one = component(n)
    two = []
    for b in data:
        for i,j in combinations(range(n+1),2):
            for a,c in product("AB",repeat=2):
                z = "AA1"+b[:i]+a+b[i:j]+c+b[j:]+"1"
                if permitted(z,1):
                    two.append(z)
    def perturb(words):
        idx = {x:i for i,x in enumerate(words)}
        mat = sp.lil_matrix((len(idx),)*2)
        for j,x in enumerate(words):
            for y,t,v in moves(x):
                if t=="R":
                    mat[idx[y],j] += h*v
            for y,v in transitions(x):
                if y in idx:
                    mat[idx[y],j] += v
        assert abs(mat-mat.T).sum()==0
        return mat.tocsc()
    K1,K2,U,D = double(n,0)
    V1,V2 = perturb(one),perturb(two)
    a = spsolve(K1,U)
    b = spsolve(K1,V1@a)
    c = spsolve(K1,V1@b)
    p = spsolve(K2,D@a)
    z = D@b+V2@p
    cross = p.T@(D@c)
    assert residual(cross+cross.T)<1e-11
    return -z.T@spsolve(K2,z)-cross-cross.T


def compressed(n,h):
    price,m,gap,w,_,_ = map(float,params(n))
    f2 = m+price-10/9
    one = list(combinations(range(n+1),1))
    two = list(combinations(range(n+1),2))
    K1,_ = graph(one,m+gap,w)
    K2,_ = graph(two,2*m+f2,w)
    G = np.linalg.inv(K1.toarray())
    v = G[:,0]
    t = np.r_[v[1:],0]+h*v
    z = np.linalg.solve(K2.toarray(),[v[j] if i==0 else 0. for i,j in two])
    B = dict(zip(two,z))
    A = np.zeros((2**n,)*2)
    for bit in range(2**n):
        for front in (False,True):
            cuts = [(i,j) for i,j in two if j>i+1 or
                    ((bit>>(n-j))&1)==int(not front)]
            K,_ = graph(cuts,2*m+f2,w)
            Y = np.zeros((len(cuts),n+1))
            for a,(i,j) in enumerate(cuts):
                if front:
                    Y[a,j] += h*B[i,j]+B.get((i,j+1),0)
                    if i==0:
                        Y[a,:] += G[j]*t
                else:
                    Y[a,i] = h*B[i,j]+B.get((i+1,j),0)
            C = Y.T@np.linalg.solve(K.toarray(),Y)
            ids = [bit^((1<<n)-(1<<(n-k))) for k in range(n+1)]
            sign = [2*((bit>>(n-1-k))&1)-1 if k<n else 1 for k in range(n+1)]
            A[np.ix_(ids,ids)] -= C*np.outer(sign,sign)
    return A


def check(n,h):
    q = compressed(n,h)
    p = physical(n,h)
    assert residual(p-q)<1e-10, residual(p-q)
    edges = [(i,i^(1<<j)) for i in range(2**n) for j in range(n)
             if abs(q[i,i^(1<<j)])>1e-12]
    anchor = 1 if h else 2
    if not h:
        opposite = np.arange(len(q)) % 2
        assert abs(q[opposite[:,None]!=opposite[None,:]]).max()<1e-12
    for i in range(2**n):
        assert (i,i^anchor) in edges
        for j in range(1 if h else 2,n):
            k=i^(1<<j)
            assert (i,k) in edges or (i^anchor,k^anchor) in edges
    print(n,h,"residual below 1e-10, directed single flips",len(edges))


if __name__=="__main__":
    for n in range(2,6):
        for h in (0.,0.25):
            check(n,h)
