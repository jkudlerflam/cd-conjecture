"""Exact subdivision of the common neutral-moment discrepancy on all t>0."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, lcm

import numpy as np

PAIRS=tuple(combinations(range(4),2))
SPLITS=((0,1,2,3),(0,2,1,3),(0,3,1,2))


def geometries(table):
    for loc in product(*(range(s//4) for s in table.shape)):
        yield loc,table[np.ix_(*[[0,*range(4*k+1,4*k+5)] for k in loc])]


def get(z,changes):
    return z[tuple(changes.get(i,0) for i in range(4))]


def multiply(*factors):
    p=[1]
    for f in factors:
        v=[0]*(len(p)+len(f)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(f):
                v[i+j]+=a*b
        p=v
    return p


def neutral(z):
    """Coefficients in increasing powers of t, with no correlation subtraction."""
    def moment(idx):
        return Q(float(z[tuple(idx)]))
    g={}
    for i,j in PAIRS:
        g[i,j]=g[j,i]=[Q(float(get(z,{i:a,j:a}))) for a in (1,2)]
    for i,j,k,l in SPLITS:
        s=[1 if q in (i,j) else -1 for q in range(4)]
        f0=moment([1]*4)
        f1=-sum(s[r]*s[w]*moment([1+(q in (r,w)) for q in range(4)])
                for r,w in PAIRS)
        f2=moment([2]*4)
        yield (multiply([f0,f1,f2],g[i,j],g[k,l]),
               multiply(g[i,k],g[i,l],g[j,k],g[j,l]))


def bernstein(P,Q0):
    """Clear the common denominator after z=t/(1+t). Both rows scaled equally."""
    assert len(P)==len(Q0)==5
    b=[Q(c,comb(4,i)) for row in (P,Q0) for i,c in enumerate(row)]
    s=lcm(*(x.denominator for x in b))
    v=[int(c*s) for c in b]
    h=gcd(*v) or 1
    return tuple(x//h for x in v[:5]),tuple(x//h for x in v[5:])


def halve(p):
    """de Casteljau at the midpoint, both subintervals scaled by 16."""
    a,b,c,d,e=p
    x=a+4*b+6*c+4*d+e
    return ((16*a,8*(a+b),4*(a+2*b+c),2*(a+3*b+3*c+d),x),
            (x,2*(b+3*c+3*d+e),4*(c+2*d+e),8*(d+e),16*e))


def child(rows):
    left,right=[],[]
    for p,q in rows:
        a,b=halve(p)
        c,d=halve(q)
        left.append((a,c))
        right.append((b,d))
    return left,right


def infeasible(rows,goal):
    for p,q in rows:
        if max(p)<=0 or max(q)<=0:
            return True
        if goal is not None:
            a,b=goal.numerator,goal.denominator
            if all(a*x<=b*y for x,y in zip(p,q)) or all(a*y<=b*x for x,y in zip(p,q)):
                return True
    return False


def bound(rows,tol=Q(1,10**9),depth_limit=54,node_limit=100000):
    """Certify upper-tol <= inf max(P/Q,Q/P) <= upper where all P,Q positive."""
    cells=[(0,[bernstein(p,q) for p,q in rows])]
    best=pos=None
    count=0
    for depth in range(depth_limit):
        todo=[]
        for i,cur in cells:
            count+=1
            if count>node_limit:
                raise ValueError("subdivision node limit reached")
            if infeasible(cur,best-tol if best is not None else None):
                continue
            left,right=child(cur)
            if all(p[4]>0 and q[4]>0 for p,q in left):
                m=max(Q(max(p[4],q[4]),min(p[4],q[4])) for p,q in left)
                if best is None or m<best:
                    best=m
                    j=2*i+1
                    pos=Q(j,2**(depth+1)-j)
            todo.extend(((2*i,left),(2*i+1,right)))
        if best is not None and (best<=1+tol or not todo):
            return pos,best,count
        if not todo:
            raise ValueError("no common positive products")
        cells=todo
    raise ValueError("unresolved interval, increase depth limit")


def calibration(table,tol=Q(1,10**9)):
    rows=[row for loc,z in geometries(table) for row in neutral(z)]
    return bound(rows,tol)
