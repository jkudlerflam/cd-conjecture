"""Variational bounds on the five-hole self energy with an exact residual."""
from itertools import product, accumulate
from collections import defaultdict
from fractions import Fraction as Q
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg

source=(1,)*4


def hops(d):
    pos=list(accumulate((0,)+d))
    for count in (1,2):
        for j in range(6-count):
            for shift in (-1,1):
                if count==2 and d[j]!=1:
                    continue
                a=[x+shift*(j<=i<j+count) for i,x in enumerate(pos)]
                s=tuple(y-x for x,y in zip(a,a[1:]))
                if min(s)>0:
                    yield s,count


def prices(d):
    return d.count(1)+sum(x==1 and y==1 for x,y in zip(d,d[1:]))


def candidate(u,m):
    points=list(product(range(1,m+1),repeat=4))
    idx={d:i for i,d in enumerate(points)}
    row,col,data=[],[],[]
    for i,d in enumerate(points):
        row.append(i)
        col.append(i)
        data.append(float(10*u)-2*prices(d)/3)
        for a,k in hops(d):
            if a in idx:
                row.append(idx[a])
                col.append(i)
                data.append(-float(u) if k==1 else 1.)
    A=sp.csc_matrix((data,(row,col)),shape=(len(points),)*2)
    assert abs(A-A.T).sum()==0
    x,info=cg(A,np.eye(1,len(points))[0],rtol=1e-12)
    assert info==0
    return {d:int(round(y*10**13)) for d,y in zip(points,x)}


def bounds(u,m):
    x=candidate(u,m)
    L=10**13
    a,b=u.numerator,u.denominator
    r=defaultdict(int,{source:3*b*L})
    for d,y in x.items():
        if not y:
            continue
        r[d]-=(30*a-2*b*prices(d))*y
        for v,k in hops(d):
            r[v]+=(3*a if k==1 else -3*b)*y
    lower=Q(x[source],L)+Q(sum(x.get(d,0)*z for d,z in r.items()),3*b*L**2)
    w=defaultdict(int)
    for d,z in r.items():
        if z:
            for j in range(1,d[0]+1):
                w[(j,)+d[1:]]+=z
    loss=Q(sum(y*y for y in w.values()),(3*b*L)**2)/(u-Q(139,200))
    base=u*u/2+2*u/3-Q(2,3)
    return lower,lower+loss,base-Q(16,9)*(lower+loss),base-Q(16,9)*lower


if __name__=="__main__":
    for s,lo,hi in (("0.955881462","-4e-10","-3e-10"),
                    ("0.955881463","2e-9","3e-9"),
                    ("1","0.1163268464","0.1163268465")):
        g,h,a,b=bounds(Q(s),10)
        assert Q(lo)<a<=b<Q(hi)
        print(s,"shift in",lo,hi)
        if s=="1":
            assert Q("0.2158161488")<g<=h<Q("0.2158161489")
            print("five-hole inverse in 0.2158161488 0.2158161489")
