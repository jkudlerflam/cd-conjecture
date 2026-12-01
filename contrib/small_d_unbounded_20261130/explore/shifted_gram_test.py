# signature of sym part of C_{i+1,j} (offset-by-one Gram at leading large-mass order), exact
from fractions import Fraction as F
from math import factorial as f
import sympy as sp
def C(r,s): return F(f(2*r+2*s+2), f(2*r+1)*f(2*s+1))
def inertia(M):
    # LDL^T-free: use sympy exact characteristic sign via Sturm is heavy; use leading principal minors
    n=M.shape[0]; signs=[]
    prev=1
    pos=neg=0
    for k in range(1,n+1):
        d=M[:k,:k].det()
        if d==0: return None
        if (d>0)==(prev>0): pos+=1
        else: neg+=1
        prev=d
    return pos,neg
for n in range(2,13):
    for off in (0,1):
        M=sp.Matrix(n,n,lambda i,j: sp.Rational(C(i+off,j)+C(j+off,i)))
        print(n, 'offset',off, inertia(M))
