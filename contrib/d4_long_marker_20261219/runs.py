"""Check the finite-run formulas and full small spin Hamiltonian."""
from fractions import Fraction as F
from itertools import product
import numpy as np


def values(n):
    assert n>=2
    t = F(n-1,n)
    r = 2*t/(1+t*t)
    s = (1-t*t)/(1+t*t)
    R = lambda k: 2*(1-t**(k-1))/(s*(1+t**(k-1)))
    p = (R(n+1)-R(n-1))/2
    sig = R(n)-(R(n-1)+R(n+1))/2
    m = R(n)-p*(n-1)
    U = 176/(s*sig*(1-r)**2)
    return r,s,p,sig,m,U,R


def run_matrices(k,r):
    assert k>=2
    d = 1<<k
    K = np.zeros((d,d))
    V = np.zeros_like(K)
    for i in range(d):
        for j in range(k-1):
            x = (i>>j)&3
            if x:
                K[i,i]+=1.
            if x in (1,2):
                K[i,i^(3<<j)]-=r
        V[i,i^1]+=1.
        V[i,i^(1<<(k-1))]-=1.
    return K,V


def small(n,U):
    r,s,p,sig,m,_,R = values(n)
    r,p,sig,m = map(float,(r,p,sig,m))
    energies = {1:0.}
    for k in range(2,9):
        K,V = run_matrices(k,r)
        indices = [1<<a for a in range(k)]
        D = K[np.ix_(indices,indices)]
        u = V[indices,0]
        assert abs(u@np.linalg.solve(D,u)-float(R(k)))<1.e-11
        e = np.linalg.eigvalsh(U*K+np.sqrt(U)*V)
        assert e[1]-e[0]>sig/2
        energies[k] = e[0]
    ms = -energies[n]-p*(n-1)
    costs = [ms+p*(k-1)+x for k,x in energies.items()]
    print("n",n,"U",U,"m*",round(ms,9),"costs",*(round(x,6) for x in costs))
    return energies


def periodic(L,d,n,U,energies):
    """Literal bond matrix on d physical letters with d-2 ordinary letters."""
    r,s,p,sig,m,_,_ = values(n)
    r,p,sig = map(float,(r,p,sig))
    m = -energies[n]-p*(n-1)
    C = np.diag([1.,1.]+[0.]*(d-2))
    X = np.zeros_like(C)
    X[0,1] = X[1,0] = 1
    A = np.zeros_like(C)
    A[0,0] = 1
    cc = np.kron(C,C)
    D = cc-np.kron(A,A)
    D[1,d] = D[d,1] = -r
    v = np.kron(X,C)-np.kron(C,X)
    bond = U*D+np.sqrt(U)*v+(p-m)*cc
    bond += m*(np.kron(C,np.eye(d))+np.kron(np.eye(d),C))/2
    H = np.zeros((d**L,d**L))
    base = np.kron(bond,np.eye(d**(L-2))).reshape([d]*2*L)
    for i in range(L):
        order = list(np.roll(np.arange(L),i))
        H += base.transpose(order+[j+L for j in order]).reshape(H.shape)
    dec = np.zeros(len(H))
    predicted,packed = 0,0
    for idx,word in enumerate(product(range(d),repeat=L)):
        starts = [i for i,j in enumerate(word) if j<2 and word[i-1]>=2]
        dec[idx] = len(starts)
        if 1 in word:
            continue
        if word.count(0)==n*len(starts) and all(
                word[(j+a)%L]==0 for j in starts for a in range(n)):
            predicted+=1
            if (n+1)*len(starts)==L:
                packed+=1
    vals = np.linalg.eigvalsh(H)
    assert abs(vals[0])<1.e-9 and np.count_nonzero(vals<1.e-9)==predicted
    print("full L",L,"d",d,"rank",predicted,"gap",round(vals[predicted],8))
    if packed:
        z = np.linalg.eigvalsh(H-np.diag(dec*sig/4))
        assert abs(z[0]+sig*L/(4*(n+1)))<1.e-9
        assert np.count_nonzero(z<z[0]+1.e-9)==packed==(n+1)*(d-2)**(L//(n+1))
        print("packed rank",packed,"gap",round(z[packed]-z[0],8))


def main():
    for n in range(2,81):
        r,s,p,sig,m,U,R = values(n)
        assert sig>=F(1,64*n) and m>=(n-1)*sig and U*(1-r)**2>=64
        for k in range(1,2*n+2):
            assert m+p*(k-1)-R(k)>=sig*abs(n-k)
    print("exact supporting lines n=2..80, k=1..2n+1")
    for n in (2,3,4,5):
        _,_,p,sig,m,U,_ = values(n)
        print("p sigma m U_bound",*(f"{float(x):.7g}" for x in (p,sig,m,U)))
        E = small(n,256.)
        if n==2:
            periodic(6,3,n,256.,E)
        if n==3:
            periodic(4,4,n,256.,E)
        if n==4:
            periodic(5,4,n,256.,E)


if __name__=="__main__":
    main()
