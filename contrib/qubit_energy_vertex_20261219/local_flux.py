"""Matched-geometry speed tests for the two signs, without fitting image weights."""
from pathlib import Path
import sys
import numpy as np
from numpy.linalg import eigh,norm,svd
from flux_fit import read


def root(A,power):
    v,Q=eigh((A+A.T)/2)
    if v.min()<=0:
        raise ValueError("indefinite metric")
    return (Q*v**power)@Q.T


def split(A):
    return [(M+M.T)/2 for M in (A[:2,:2],A[2:,2:])]


def local(data,where):
    d,b,p,q,r,s,C,H,J=data
    a,i,j=where
    c=split(-C[i,j])
    g=split(H[where])
    left,right=J[where][:2,2:],J[where][2:,:2].T
    M=(left+right)/(2*r[where])
    f=np.array([(p[where]+t*q[where])/(d[i,j]+t*b[i,j]) for t in (1,-1)])
    assert min(f)>0 and r[where]>abs(s[where])
    c0=np.sqrt(d[i,j]**2-b[i,j]**2)
    g0=np.sqrt(p[where]**2-q[where]**2)
    A,B=[root(x,-.5) for x in c]
    R,S=[root(x,-.5) for x in g]
    D=c0*A@M@B
    G=g0*R@M@S
    X,Y=A@g[0]@A,B@g[1]@B
    L,v,Z=svd(D)
    W=L@Z
    if not v.min()>0:
        raise ValueError("singular direct flux")
    V=(L*np.sqrt(v))@L.T
    T=(L*v**(-.5))@L.T
    Y=W@Y@W.T
    full=D@W.T
    guess=X@Y/np.prod(f)
    closure=norm(full-guess)/norm(full)
    slow=norm(T@(full-guess)@T,ord=2)
    # Check whether the two energy factors use opposite signs.
    av=f.mean()
    step=(f[0]-f[1])/2
    if abs(step)<1.e-10*av:
        raise ValueError("reflection signs indistinguishable")
    image=(X@T-av*np.eye(2))/step
    signs=norm(image-image.T)+norm(image@image-np.eye(2))
    delta=c0*A@((left-right)/(2*r[where]))@B
    diff=norm(delta-s[where]/r[where]*image@D)/norm(D)
    # Alternative test for the aligned speed matrix using V directly.
    estimate=norm((X+Y)/(2*av)-V)/norm(V)
    return np.r_[np.sqrt(v[::-1]),svd(G,compute_uv=False)[::-1],
                 closure,slow,signs,diff,estimate]


def report(data):
    rows=np.array([local(data,k) for k in np.ndindex(3,3,3)])
    print("placement C_low C_high H_low H_high product balanced signs image sum")
    for sub,row in zip(np.ndindex(3,3,3),rows):
        print("".join(map(str,sub))," ".join("%.8g"%x for x in row))
    for k,y in zip(("min","median","max"),np.quantile(rows,[0,.5,1],axis=0)):
        print(k," ".join("%.8g"%x for x in y))


def self_test():
    from test_flux_fit import generate
    for L in (128,256):
        data,v=generate(L)
        for signs in (1,-1):
            inp=(*data[:-1],data[-1]*signs)
            for where in np.ndindex(3,3,3):
                out=local(inp,where)
                err=out-np.r_[v,v,np.zeros(5)]
                assert np.max(abs(err))<1.e-9
        print(L,"all placements and both flux signs checked")


def extra_test():
    rng=np.random.default_rng(1009)
    d,b,p,q,r,s=[np.array([[x]]) for x in (4.,1.5,7.,1.,6.,.7)]
    p,q,r,s=[x[None] for x in (p,q,r,s)]
    for n in (2,3,5,12):
        for trial in range(24):
            A=rng.standard_normal((2,n))
            B=rng.standard_normal((2,n))
            v=rng.uniform(.15,.85,n)
            if trial%3==0:
                v[:]=v.mean()
            t=rng.choice([-1.,1.],n)
            C=np.zeros((1,1,4,4))
            H=np.zeros((1,1,1,4,4))
            J=np.zeros_like(H)
            for x,u,w in [(A,t,slice(2)),(B,-t,slice(2,4))]:
                C[0,0,w,w]=-(x*(4+u*1.5))@x.T
                H[0,0,0,w,w]=(x*((7+u)*v))@x.T
            J[0,0,0,:2,2:]=(A*((6+.7*t)*v**2))@B.T
            J[0,0,0,2:,:2]=(B*((6-.7*t)*v**2))@A.T
            out=local((d,b,p,q,r,s,C,H,J),(0,0,0))
            assert np.max(out[:4])<v.max()+1.e-8
            if n==2:
                assert np.max(abs(out-np.r_[np.sort(v),np.sort(v),np.zeros(5)]))<1.e-8
    print("96 mixed-rank trials checked")


if __name__=="__main__":
    self_test()
    extra_test()
    for name in sys.argv[1:]:
        print(Path(name).name)
        report(read(name))
