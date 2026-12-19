"""Physical two-tape inverses and coefficient checks. NumPy and SciPy."""
from math import comb
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csc_matrix, eye, kron
from scipy.sparse.linalg import splu

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"edge_readout_20261219"))
from check import coefficients, leg


def calc(n,t,strong):
    d=2**n
    m=2*(n+1)*d
    def make(left):
        h,v=leg(n,left)
        h[:2*d,:2*d]-=np.eye(2*d)
        if strong:
            i,j=np.indices(h.shape)
            pos=i//(2*d)!=j//(2*d)
            h[pos],v[pos]=v[pos].copy(),h[pos].copy()
        v[:2*d,:2*d]+=np.eye(2*d)*(1 if left else 0)
        v[-2*d:,-2*d:]+=np.eye(2*d)*(2 if left else 1)
        return csc_matrix(h+t*v)
    solve=splu((kron(make(True),eye(m))+kron(eye(m),make(False))).tocsc()).solve
    total=np.zeros((d*d,d*d),complex)
    for s,q in np.ndindex(2,2):
        ids=[((2*n+s)*d+x)*m+q*d+y for x in range(d) for y in range(d)]
        a=np.zeros((m*m,d*d),complex)
        a[ids]=np.eye(d*d)
        w=(1+t*t)**2 if s==q else 4*t*t
        total-=w*solve(a)[ids]/(2*((1+t*t)**2+4*t*t))
    return coefficients(total,n)


def exact(n):
    def u(k):
        return np.array([0 if (k-i)%2 else (-1)**((k-i)//2)*comb((k+i)//2,i)
                         for i in range(k+1)] or [0],dtype=object)
    for j in range(n//2):
        v=np.polynomial.polynomial.polysub(np.convolve(u(j),u(n-2-j)),
                                           np.convolve(u(j-1),u(n-1-j)))
        assert np.array_equal(v,u(n-2-2*j))
        if j:
            v=np.polynomial.polynomial.polysub(np.convolve(u(j),u(n-1-j)),
                                               np.convolve(u(j-1),u(n-j)))
            assert np.array_equal(v,u(n-1-2*j))


if __name__=="__main__":
    for n in range(2,66,2):
        exact(n)
    print("integer identities through n=64")
    print("n t span_error swap_error signed_symmetric_eigenvalues")
    for n,t in [(2,.004),(2,.08),(3,.08)]:
        b,y=calc(n,t,True)
        a,x=calc(n,t,False)
        err=abs(b-(-1)**(n-1+np.add.outer(np.arange(n),np.arange(n)))*a).max()
        eig=np.linalg.eigvalsh((-1)**(n-1)*(b+b.T)/2)
        print(n,t,max(x,y),err,eig)
        assert max(err,x,y)<5.e-15
        if n%2==0:
            assert (min(eig)>0)==(t<.01)
