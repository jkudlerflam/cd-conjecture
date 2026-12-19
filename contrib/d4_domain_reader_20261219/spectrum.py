"""Path characteristic polynomial and checks in the ungauged species basis."""
import numpy as np
from numpy.polynomial import Polynomial
from domain import read,amp


def polynomials(k,w,g,m=0):
    """D on k vertices and the numerator of the final resolvent."""
    x=Polynomial([0,1])
    A=w*w+g*g
    B=w*w-g*g
    C=2*w*g
    prev,D=Polynomial([1]),x*x-m*m
    a,b,v=x,Polynomial([m]),[]
    for _ in range(k-1):
        prev,D,a,b,v=(D,(x*x-m*m)*D-2*x*A*a-2*m*B*b+B*B*prev,
                      x*D-A*a,m*D+B*b,[B*t for t in v]+[-C*a])
    test=a*a-b*b-sum(t*t for t in v)-D*prev
    assert not np.any(test.coef)
    return D,a,b,v


def dense(n,w,g,m):
    h=np.zeros(((n+1)*2**(n+1),)*2)
    for j in range(n+1):
        for bits in range(2**n):
            for s in (0,1):
                i=(j*2+s)*2**n+bits
                h[i,i]=m*(1-2*s)
            if j==n:
                continue
            for a,d,t,u in read(w,g):
                if (bits>>j)&1!=d:
                    continue
                i=(j*2+a)*2**n+bits
                l=((j+1)*2+u)*2**n+(bits^((t^d)<<j))
                h[i,l]=h[l,i]=amp(a,d,t,w,g)
    return h


def equal(n,w=1):
    if not n:
        return 0.
    l,r=0.,np.pi/2
    for _ in range(62):
        theta=(l+r)/2
        if (n+1)*theta+np.arcsin(np.sin(theta)/np.sqrt(2))<np.pi:
            l=theta
        else:
            r=theta
    c=np.cos((l+r)/2)
    return np.sqrt(2)*w*(c+np.sqrt(1+c*c))


if __name__=="__main__":
    print("w g m n  maximum_spectral_error")
    for w,g,m in [(2,1,0),(1,2,1),(1,1,0)]:
        for n in range(1,6):
            D,a,b,v=polynomials(n+1,w,g,m)
            h=dense(n,w,g,m)
            ev=np.linalg.eigvalsh(h)
            roots=D.roots()
            target=np.repeat(roots,2**n)
            err=max(abs(ev-target))
            assert err<1.e-6
            if w==g:
                assert abs(ev[-1]-equal(n,w))<1.e-12
            print(w,g,m,n,"%.1e"%err)
    print("n  equal_gain  midpoint_price  length_slack")
    for n in [1,2,4,8,16,32,64,128]:
        lo,f,hi=[equal(j) for j in (n-1,n,n+1)]
        print(n,"%.12f %.12f %.6g"%(f,f-(n+4)*(hi-lo)/2,f-(lo+hi)/2))
