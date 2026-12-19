"""Exact determinant checks for the fully data-independent source."""
from fractions import Fraction as F
from itertools import product

def coeff(k,x,y,r,s):
    if r==s==0:
        return x+y
    a,b = (1+F(t,2) if t else F(0) for t in (r,s))
    u = k*k*(1/(a+2*k)+1/(b+2*k))
    h = 1+2*k+a+b-u
    f = u*u/(h*h-F(1,4))
    d = 1+2*k-u-f*h
    return (d-(x+f*y)/2)/(d*d-(1+f*f)/4)

def det(k,x):
    alpha=F(3,4)+2*k
    y=(1+k-x/2)/alpha-x
    def joint(i,j):
        def f(r,s):
            return coeff(k,x,y,r,s)
        return sum(r**i*s**j*(f(r,s)-f(r,0)-f(0,s)+f(0,0))
                   for r,s in product((1,-1),repeat=2))/4
    return joint(0,0)*joint(1,1)-joint(1,0)*joint(0,1)

def quad(k):
    c=det(k,F(0))
    p,n=det(k,F(1)),det(k,F(-1))
    return (p+n)/2-c,(p-n)/2,c

def direct(k):
    import sys
    from pathlib import Path
    import numpy as np
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"d4_domain_reader_20261219"))
    from junction import I,X,Y,V,both,place,bad,cost,p as head
    x = F(1,2)
    y = (1+k-x/2)/(F(3,4)+2*k)-x
    assert x*x+y*y < 1
    z = np.sqrt(float(1-x*x-y*y))
    p = np.array([1+z,complex(x,y)])/np.sqrt(2*(1+z))
    image = V@p[:,None]
    error = 0.
    for l,r in product((0,1), repeat=2):
        D = (2*float(k)*(place(1,cost)+place(3,cost))+place(2,bad)
             +l*place(0,bad)+r*place(4,bad))
        M = both(head if l else np.eye(4),image,head if r else np.eye(4))
        result = M.conj().T@np.linalg.solve(D,M)
        def options(touch,op):
            if touch:
                return [(s,(I+s*op)/2) for s in (1,-1)]
            return [(0,np.eye(4))]
        expect = sum(float(coeff(k,x,y,a,b))*both(L,R)
                     for a,L in options(l,X) for b,R in options(r,Y))
        error = max(error,np.linalg.norm(result-expect))
    assert error < 1e-12


if __name__ == "__main__":
    for k in (F(1,10),F(1,4),F(1,2)):
        a,b,c = quad(k)
        assert a < 0
        if k == F(1,10):
            assert b*b < 4*a*c
        else:
            assert a+c > abs(b)
        direct(k)
        print("kappa",k,"quadratic",*(float(t) for t in (a,b,c)),
              "all six-site checks < 1e-12")
