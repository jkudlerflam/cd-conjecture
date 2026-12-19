"""Exact corner coefficients and direct simultaneous wall return for four letters."""
from fractions import Fraction as F
from itertools import product
import numpy as np
from contact import both,I,X,Z,p

Y=1j*X@Z
S=(X+Y)/np.sqrt(2.)
T=I+X/2
V=np.eye(4)[:,[0,3]]
bad=V@T@V.T
cost=(np.eye(4)+both(X,S))/2
a=np.sqrt((3+np.sqrt(5.))/6)
psi=V@np.array([a,1/(3*a)])
omega=V@np.array([1,-(1+1j)/np.sqrt(2.)])/np.sqrt(2.)


def value(x,y):
    """One contact sign each. 0 denotes no contact."""
    a,b=[1+F(s,2) if s else F(0) for s in (x,y)]
    if not a and not b:
        return F(2,3)
    u=(1/(1+a)+1/(1+b))/4
    h=2+a+b-u
    f=u*u/(h*h-F(1,4))
    m=2-u-f*h
    return (m-F(1,3))/(m*m-F(1,4)*(1+f*f))


def joint():
    # row index X, column index Y, with constant component first.
    def delta(x,y):
        return value(x,y)-value(x,0)-value(0,y)+value(0,0)
    return np.array([[sum(delta(x,y)*x**i*y**j for x,y in product((1,-1),repeat=2))/4
                      for j in range(2)] for i in range(2)])


def place(k,O):
    return both(np.eye(1<<k),O,np.eye(1<<(4-k)))


def direct(l,r):
    # Post-swap neighborhood has group pattern ? Y X Y X ?.
    # When a head touches from either side, both of its sites are included.
    L=p if l else np.eye(4)
    R=p if r else np.eye(4)
    inj=both(L,psi[:,None],R)
    D=place(1,cost)+place(2,bad)+place(3,cost)
    if l:
        D+=place(0,bad)
    if r:
        D+=place(4,bad)
    raw=inj.conj().T@np.linalg.solve(D,inj)
    def projs(contact,A):
        if not contact:
            return [(0,np.eye(4))]
        return [(s,(I+s*A)/2) for s in (1,-1)]
    intended=sum(float(value(x,y))*both(U,W)
                 for x,U in projs(l,X) for y,W in projs(r,Y))
    return np.max(abs(raw-intended))


if __name__=="__main__":
    assert np.linalg.norm(cost@omega)<1.e-14
    assert abs(np.linalg.norm(V.T@psi)**2-1)<1.e-14
    print("x y exact_inverse")
    for x,y in product((0,1,-1),repeat=2):
        print(x,y,value(x,y))
    D=joint()
    d=D[0,0]*D[1,1]-D[0,1]*D[1,0]
    assert d
    print("mixed coefficients")
    print(D)
    print("determinant",d,float(d))
    for l,r in product((0,1),repeat=2):
        err=direct(l,r)
        print("contacts",l,r,"max_error %.4g"%err)
        assert err<1.e-12
