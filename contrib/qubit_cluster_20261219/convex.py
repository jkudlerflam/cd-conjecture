"""Exact curvature sign of the blocked two-particle branch."""
from math import comb

import sympy as sp

x, y, z = sp.symbols("x y z")
D, a = x+2, y-2
H = x*(3*x+4)/2
U = H*(x+y)**2/(y*D)
T = D+a**2/D+H
dx = sp.cancel(-sp.diff(U,y)/sp.diff(U,x))


def along(v):
    return sp.cancel(sp.diff(v,y)+dx*sp.diff(v,x))


den = y**2*(9*x**3+3*x**2*y+32*x**2+12*x*y+24*x+8*y)**3
num = sp.Poly(sp.cancel(den*along(along(T))), x, y, domain=sp.ZZ)
poly = sp.Poly(sp.cancel(num.as_expr().subs(x,y**2*z)/y**5), y, z, domain=sp.ZZ)
print("terms and degrees after substitution", len(poly.terms()), poly.degree_list())


def box(Y,Z):
    m,n = poly.degree_list()
    # Clear the two denominators from (Y s/(1+s), Z t/(1+t)).
    out = [[0]*(n+1) for _ in range(m+1)]
    for (i,j),v in poly.terms():
        c = v*Y**i*Z**j
        for ii in range(i,m+1):
            for jj in range(j,n+1):
                out[ii][jj] += c*comb(m-i,ii-i)*comb(n-j,jj-j)
    lower = min(min(row) for row in out)
    assert lower > 0
    print("box", Y, Z, "number of coefficients", (m+1)*(n+1), "min", lower)


for i,j in [(2,3),(sp.Rational(5,2),4),(3,5),(4,6)]:
    box(i,sp.Rational(1,j))

R = sp.Rational
left, right = R(18580819,10**7), R(18580820,10**7)
gap = D*H-(x+4)**2
assert gap.subs(x,left)<0<gap.subs(x,right)
assert R(444743,100000)<H.subs(x,left)/2<H.subs(x,right)/2<R(444744,100000)
print("u threshold strictly between 4.44743 and 4.44744")

l, r = R(21475964040,10**11), R(21475964041,10**11)
assert U.subs({x:l,y:4})<1<U.subs({x:r,y:4})
# T increases with x for D>2 at y=4.
assert R(451952653,10**8)<T.subs({x:l,y:4})<T.subs({x:r,y:4})<R(451952654,10**8)
print("pair bottom at u=1 strictly between -4.51952654 and -4.51952653")
