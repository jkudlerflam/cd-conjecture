"""Unequal charge contact, exact scalar prices, and wall exchange through a full tape."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from contact import X,Z,p,q,r,both,D
from spectrum import dense


def price(a,b):
    z=(F(1,1+a)+F(1,1+b))/4
    return F(5,7)-1/(2-z-z*z/(3+a+b-z))


def hard(n,j):
    plus=np.full(4,.5)
    minus=np.array([1.,-1.,-1.,1.])*.5
    op=np.outer(plus,plus)+2*np.outer(minus,minus)
    return both(np.eye(2**j),op,np.eye(2**(n-j-2)))


def contact(a,b):
    left=q[:,[a-1]] if a else np.eye(4)
    right=q[:,[2-b]] if b else np.eye(4)
    v=both(left,r,right)
    charge=D(6,1,Z)+hard(6,2)+D(6,3,Z)
    if a:
        charge+=hard(6,0)
    if b:
        charge+=hard(6,4)
    eff=(5/7)*np.eye(v.shape[1])-v.T@np.linalg.solve(charge,v)
    return np.max(abs(eff-float(price(a,b))*np.eye(v.shape[1])))


def exchange(n,g):
    # H_1 costs one, H_0 costs zero. Derivatives are on H_0 only.
    H=dense(n,1,g,-.5)+.5*np.eye((n+1)*2**(n+1))
    d=2**n
    lev,U=np.linalg.eigh(H)
    delta=lev[d:]-lev[0]
    assert np.ptp(lev[:d])<1.e-10 and delta.min()>1.e-5
    V=U[:,:d]
    A=V[:d].T@U[:d,d:]
    B=V[-2*d:-d].T@U[-2*d:-d,d:]
    chi=-(A/delta)@B.T
    chi+=chi.T.copy()
    coeff=chi.trace()/d
    err=np.max(abs(chi-coeff*np.eye(d)))
    weights=np.array([k.bit_count() for k in range(d)])
    field=(V.T*(np.tile(weights,2*(n+1))))@V
    e=np.linalg.eigvalsh(field)
    return coeff,err,e[1]-e[0]


def exact(n):
    theta=np.pi/(n+2)
    return 6*np.sin(theta)**2*np.cos(theta)/(n+2)**2


if __name__=="__main__":
    for a,b in product(range(3),repeat=2):
        err=contact(a,b)
        assert err<1.e-12
        print(a,b,price(a,b),"%.1e"%err)
    print("n g mixed_derivative scalar_error field_gap J")
    for n,g in product(range(1,6),(0,.25,1.)):
        chi,err,gap=exchange(n,g)
        assert err<1.e-11
        if g==0:
            assert abs(chi-exact(n))<1.e-11
        print(n,g,"%.9f %.1e %.6f %.9g"%(chi,err,gap,chi/92**2))
