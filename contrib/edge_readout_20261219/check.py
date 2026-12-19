"""Literal signed two-leg inverse versus edge profiles and the coupling interchange."""
from math import comb
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.sparse import csc_matrix, eye, kron
from scipy.sparse.linalg import splu


def path(n):
    h=4*np.eye(n+1)-np.eye(n+1,k=1)-np.eye(n+1,k=-1)
    h[0,0]+=1
    return h


def gram(n):
    m=n+1
    k=np.kron(np.eye(n+2),path(n))
    k[m,0]=-1
    for j in range(n):
        k[(j+2)*m+j,m+j+1]=-1
        k[(j+2)*m+j+1,m+j]=-1
    q=np.zeros_like(k)
    q[n,n]=1
    h=solve_continuous_lyapunov(k,q)
    endpoints=(np.arange(n)+2)*m+n
    return h[np.ix_(endpoints,endpoints)]


def leg(n,left):
    d=2**n
    h=np.kron(path(n),np.eye(2*d)).astype(complex)
    v=np.zeros_like(h)
    def entry(j,s,x):
        return (2*j+s)*d+x
    for x in range(d):
        for j in range(n):
            z=(-1)**((x>>j)&1)
            i,k=entry(j,0,x),entry(j+1,0,x)
            h[i,k]=h[k,i]=-z
            for s,c in enumerate((1,-z)):
                i=entry(j,s,x)
                k=entry(j+1,1-s,x^(1<<j))
                v[i,k]=v[k,i]=c
        j=0 if left else n
        i,k=entry(j,0,x),entry(j,1,x)
        v[i,k]=1 if left else -1j
        v[k,i]=v[i,k].conjugate()
    return h,v


def literal(n,strong=False,t=None):
    """If t is absent use the first six Taylor coefficients. Turns have size t."""
    d=2**n
    m=2*d*(n+1)
    def matrices(left):
        h,v=leg(n,left)
        if strong:
            # Only interchange ordinary and bit-changing hops.
            i,j=np.indices(h.shape)
            pos=i//(2*d)!=j//(2*d)
            h[pos],v[pos]=v[pos].copy(),h[pos].copy()
        return csc_matrix(h),csc_matrix(v)
    (hl,vl),(hr,vr)=matrices(True),matrices(False)
    h=kron(hl,eye(m))+kron(eye(m),hr)
    v=kron(vl,eye(m))+kron(eye(m),vr)
    solve=splu((h if t is None else h+t*v).tocsc()).solve
    out=np.zeros((6 if t is None else 1,d*d,d*d),complex)
    for s in (0,1):
        ids=[((2*n+s)*d+x)*m+s*d+y for x in range(d) for y in range(d)]
        a=np.zeros((m*m,d*d),complex)
        a[ids]=np.eye(d*d)
        y=solve(a)
        for j in range(len(out)):
            out[j]-=.5*y[ids]
            if j+1<len(out):
                y=-solve(v@y)
    return out


def coefficients(z,n):
    d=2**n
    parity=np.diag([(-1)**x.bit_count() for x in range(d)])
    a=np.zeros((n,d,d))
    for j in range(n):
        for x in range(d):
            a[j,x^(1<<j),x]=(-1)**((x%(1<<j)).bit_count())
    rem=z-np.eye(d*d)*np.trace(z)/(d*d)
    b=np.zeros((n,n))
    for i,j in np.ndindex(n,n):
        f=-1j*np.kron(a[i],parity@a[j])
        b[i,j]=np.vdot(f,z).real/d**2
        rem-=b[i,j]*f
    assert np.max(abs(rem))<1e-14
    return b,np.max(abs(rem))


def test(n):
    t=4*gram(n)
    assert np.linalg.eigvalsh(t).min()>0
    sign=(-1)**(n-1+np.add.outer(np.arange(n),np.arange(n)))
    for strong in (False,True):
        rows=[coefficients(z,n) for z in literal(n,strong)]
        err=max(abs(b-(t*(sign if strong else 1) if j==4 else 0)).max()
                for j,(b,_) in enumerate(rows))
        assert err<2e-15
        print(n,strong,"Taylor",err,"closure",max(x for _,x in rows),"fourth",abs(t).max())
    a,x=coefficients(literal(n,False,.65)[0],n)
    b,y=coefficients(literal(n,True,.65)[0],n)
    err=np.max(abs(b-sign*a))
    assert err<1e-15
    print(n,"finite swap",err,"closure",max(x,y),"transfer",abs(a).max())


def exact(n):
    def u(k):
        return np.array([0 if (k-i)%2 else (-1)**((k-i)//2)*comb((k+i)//2,i)
                         for i in range(k+1)] or [0],dtype=object)
    def f(i):
        return np.convolve(np.polynomial.polynomial.polyadd(u(i),u(i-1)),u(n-1-i))
    ds=[f(i)-f(i-1) for i in range(1,n)]
    deg=lambda z:max(i for i,c in enumerate(z) if c)
    assert {deg(z) for z in ds}==set(range(n-1))


if __name__=="__main__":
    for n in (2,3):
        test(n)
    for n in range(2,66,2):
        exact(n)
    print("integer pivots through n=64")
