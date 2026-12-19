"""Gaussian first- and second-harmonic consistency with interval errors."""
from fractions import Fraction as Q
from math import sqrt
from itertools import product
import sys
from inspect_phase import load
from calibrate import get, PAIRS, geometries


def pairs(table):
    seen=set()
    for loc,z in geometries(table):
        for i,j in PAIRS:
            tag=(i,loc[i],j,loc[j])
            if tag in seen:
                continue
            seen.add(tag)
            x,y=(Q(float(get(z,{k:1}))) for k in (i,j))
            u,v=(Q(float(get(z,{i:k,j:k}))) for k in (1,2))
            assert x*y*u*v!=0
            yield (u/(x*y))**2,(v/(x*y))**2


def intersection(data,eps,means=False,zero=False):
    # At fixed K sign, all lower lines for K must lie below all upper lines.
    a,b=(1-eps)**2,(1+eps)**2
    assert 0<=eps<1
    ranges=[]
    for sign in (1,-1):
        d,e=(a*a,b*b) if means else (1,1)
        if sign<0:
            d,e=e,d
        lows=[(a*u/e,-b*v/e) for u,v in data]
        highs=[(b*u/d,-a*v/d) for u,v in data]
        if sign>0 or zero:
            lows.append((Q(0),Q(0)))
        if sign<0 or zero:
            highs.append((Q(0),Q(0)))
        left,right=Q(0),None
        for (r,s),(p,q) in product(lows,highs):
            # r+s*x <= p+q*x with x=t^2
            if s==q and r>p:
                break
            if s<q:
                left=max(left,(r-p)/(q-s))
            if s>q:
                bound=(p-r)/(s-q)
                right=bound if right is None else min(right,bound)
            if right is not None and (left>right or right<=0):
                break
        else:
            ranges.append((sign,left,right))
    return ranges


def minimum(data,means=False,zero=False):
    lo,hi=Q(0),Q(1,2)
    assert intersection(data,hi,means,zero)
    for i in range(27):
        mid=(lo+hi)/2
        if intersection(data,mid,means,zero):
            hi=mid
        else:
            lo=mid
    return lo,hi,intersection(data,hi,means,zero)


def run(name,table):
    data=list(pairs(table))
    print(name,"pairs",len(data))
    for mode,means,zero in (("fixed",False,False),("relaxed",True,False),
                            ("zero",False,True)):
        lo,hi,ranges=minimum(data,means,zero)
        show=" ".join("%+d [%.9f,%.9f]"%(s,sqrt(l),sqrt(r)) for s,l,r in ranges)
        print(mode,"%.10f %.10f"%(lo,hi),show)


def self_test():
    for k in (Q(-2),Q(0),Q(3)):
        data=[(k+4*v,Q(v)) for v in range(1,5)]
        for mode in (False,True):
            rows=intersection(data,Q(0),mode)
            assert rows and all(l==r==4 and s*k>=0 for s,l,r in rows)
            assert bool(intersection(data,Q(0),mode,True))==(k==0)
    # Equal ratios fail by disjoint relative intervals below epsilon = 1/3.
    data=[(Q(1),Q(1)),(Q(16),Q(1))]
    assert not intersection(data,Q(333,1000),zero=True)
    assert intersection(data,Q(1,3),zero=True)


if __name__=="__main__":
    self_test()
    for filename in sys.argv[1:]:
        table=load(filename)
        run(filename,table)
        if len(table)==9:
            run(filename+" 0000",table[:5,:5,:5,:5])
