"""Signed wall: interval checks on coefficients and independent local matrices."""
from itertools import product
from pathlib import Path
import sys
from flint import arb,ctx


def resolvent(x,y):
    """Return I,X,Y coefficients and possible no-contact exterior sign part."""
    if x==y==0:
        def g(b):
            c=b/(2*arb(2).sqrt())
            d=arb(7)/4+c
            return [arb(3)/2/d,(c-arb(1)/2)/d,c/d]
        a,b=g(1),g(-1)
        return [[(u+sign*v)/2 for u,v in zip(a,b)] for sign in [1,-1]]
    a,b=[1+arb(s)/2 if s else arb(0) for s in (x,y)]
    u=(1/(1+a)+1/(1+b))/4
    h=2+a+b-u
    f=u*u/(h*h-arb(1)/4)
    d=2-u-f*h
    r=1/(d*d-(1+f*f)/4)
    return [[r*d,-r/2,-r*f/2],[arb(0)]*3]


def params():
    x=(54-7*arb(94).sqrt())/130
    y=(42+9*arb(94).sqrt())/130
    c,s=((1+x)/2).sqrt(),((1-x)/2).sqrt()
    assert (2*c*s-y).contains(0) and (9*x+7*y-6).contains(0)
    pp=[arb(1),x,y]
    qp=[c,c,s]
    return pp,qp


def coeff(b,x,y):
    return [sum(a*v for a,v in zip(b,t)) for t in resolvent(x,y)]


def joint(b):
    def delta(x,y):
        f=lambda u,v:coeff(b,u,v)[0]
        return f(x,y)-f(x,0)-f(0,y)+f(0,0)
    return [[sum(delta(x,y)*x**i*y**j for x,y in product((1,-1),repeat=2))/4
             for j in range(2)] for i in range(2)]


def determinant(b):
    d=joint(b)
    return d[0][0]*d[1][1]-d[1][0]*d[0][1]


def direct():
    import numpy as np
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"d4_domain_reader_20261219"))
    from junction import I,X,Y,Z,V,both,place,bad,cost,p
    Q=np.diag(np.exp(1j*np.pi*np.array([-1,1])/8))
    U=both(Q,I)
    W=both(I,Q)
    A=U@bad@U.conj().T
    B=W@cost@W.conj().T
    assert np.allclose(B,(np.eye(4)+both(X,Y))/2)
    pp,qp=params()
    c,s=map(float,qp[1:])
    chi=U@V@np.array([c-1j*s,c+1j*s])/np.sqrt(2.)
    other=U@V@np.ones(2)/np.sqrt(2.)
    head=U@p
    def projections(touch,M):
        if not touch:
            return [(0,np.eye(4))]
        return [(x,(I+x*M)/2) for x in (1,-1)]
    for l,r in product((0,1),repeat=2):
        left=head if l else np.eye(4)
        right=head if r else np.eye(4)
        D=place(1,B)+place(2,A)+place(3,B)
        if l:
            D+=place(0,A)
        if r:
            D+=place(4,A)
        v=both(left,chi[:,None],right)
        solve=np.linalg.solve(D,v)
        for label,w,b in [("pp",chi,pp),("qp",other,qp)]:
            raw=both(left,w[:,None],right).conj().T@solve
            comp=sum(float(coeff(b,x,y)[0])*both(P,R)
                     for x,P in projections(l,X) for y,R in projections(r,Y))
            if not (l or r):
                comp=comp+float(coeff(b,0,0)[1])*both(I,X,Y,I)
            assert np.max(abs(raw-comp))<1.e-12
            print("inverse",l,r,label,"error < 1e-12")


if __name__=="__main__":
    ctx.prec=240
    pp,qp=params()
    assert coeff(pp,0,0)[1].contains(0) and not coeff(qp,0,0)[1].contains(0)
    a,b=determinant(pp),determinant(qp)
    assert a>0 and b<0
    for key,t in [("det_pp",a),("det_qp",b),("ratio",b/a),
                  ("exterior_qp",coeff(qp,0,0)[1])]:
        print(key,t.str(22))
    direct()
