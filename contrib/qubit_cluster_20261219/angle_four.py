"""Certify the vacuum four-hole inverse at u=1, physical phase 1.53."""
from collections import defaultdict
from itertools import accumulate,product
from flint import acb,arb,ctx
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg

ctx.prec=128
e=(1,1,1)


def entries(a):
    pos=tuple(accumulate((0,)+a))
    for m in (1,2):
        for j in range(5-m):
            if m==2 and a[j]!=1:
                continue
            for s in (-1,1):
                b=[x+s*(j<=i<j+m) for i,x in enumerate(pos)]
                d=tuple(y-x for x,y in zip(b,b[1:]))
                if min(d)>0:
                    # Column to row, wave exp(4 i theta y1).
                    yield d,(m-1)*s-2*b[0],(-1 if m==1 else 1)


def price(a):
    return 24-2*(a.count(1)+sum(x==y==1 for x,y in zip(a,a[1:])))


def solve(m,z):
    basis=list(product(range(1,m+1),repeat=3))
    idx=dict(zip(basis,range(len(basis))))
    q=-np.exp(3.06j)
    I,J,C=[],[],[]
    for i,a in enumerate(basis):
        I.append(i)
        J.append(i)
        C.append(price(a)/3-4*z)
        for d,t,s in entries(a):
            if d in idx:
                I.append(idx[d])
                J.append(i)
                C.append(s*q**t)
    H=sp.csc_matrix((C,(I,J)),shape=(len(idx),)*2)
    assert abs(H-H.getH()).sum()<1e-9
    x,info=cg(H,np.eye(1,len(idx))[0],rtol=1e-13)
    assert not info
    return dict(zip(basis,x))


def certificate(m,z):
    x=solve(m,z)
    theta=arb(153)/100-arb.pi()/2
    q=acb(0,2*theta).exp()
    # c=1-.695-2|sin(theta)|, D4>=4 theta^2 *4/pi^2
    gap=(arb(305)/1000-2*abs(theta.sin()))*(4*theta/arb.pi())**2-4*z
    assert gap>arb(6)/10000
    powers={i:q**i for i in range(-2,3)}
    r=defaultdict(acb,{e:acb(1)})
    f={p:acb(complex(v)) for p,v in x.items()}
    for p,v in f.items():
        r[p]-=(arb(price(p))/3-4*z)*v
        for d,t,s in entries(p):
            r[d]-=s*powers[t]*v
    res2=sum(v.real**2+v.imag**2 for v in r.values())
    norm2=sum(v.real**2+v.imag**2 for v in f.values())
    lo=f[e].real+sum((v.conjugate()*r[p]).real for p,v in f.items())
    hi=lo+res2/gap
    err=res2.sqrt()/gap
    n=norm2.sqrt()
    assert n>err
    return lo,hi,(n-err)**2,(n+err)**2


if __name__=="__main__":
    for z in (0,-1):
        a,b,c,d=certificate(15,z)
        sq=4*(arb(153)/100).cos()**2
        if z==0:
            assert a>arb("0.26099002046") and b<arb("0.26099002047")
            assert (1+sq*a)/2>arb("0.50086827054")
            assert (1+sq*b)/2<arb("0.50086827055")
            print("z=0   g4 in (0.26099002046, 0.26099002047)")
            print("packed coefficient in (0.50086827054, 0.50086827055)")
        else:
            assert sq*c>arb("0.0001050289571") and sq*d<arb("0.0001050289572")
            print("z=-1  density coefficient in (0.0001050289571, 0.0001050289572)")
