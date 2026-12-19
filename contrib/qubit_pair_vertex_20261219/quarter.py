"""Exact common calibration for global rotations of separated even moments."""
from fractions import Fraction as Q
from math import sqrt
from calibrate import PAIRS,SPLITS,get,geometries
from inspect_phase import load
import sys


def system(table):
    pair=[]
    fourth=[]
    for loc,z in geometries(table):
        for i,j in PAIRS:
            u,v=(Q(float(get(z,{i:k,j:k}))) for k in (1,2))
            assert u>0 and v>0
            pair.append(u/v)
        def M(idx):
            return Q(float(z[tuple(2 if i in idx else 1 for i in range(4))]))
        row=[(M((i,j)),M((k,l))) for i,j,k,l in SPLITS]
        assert M(())>0 and M(range(4))>0
        fourth.append((M(()),M(range(4)),row))
    return list(set(pair)),fourth


def feasible(data,e,full=False):
    a,b=1-e,1+e
    pair,fourth=data
    left,right=(max(pair)*a/b)**2,(min(pair)*b/a)**2
    if left>right:
        return
    def low(x):
        return x-e*abs(x)
    def high(x):
        return x+e*abs(x)
    for A,B,row in fourth:
        left=max(left,A*a/(B*b))
        right=min(right,A*b/(B*a))
        s,t=0,0
        for x,y in row:
            L,U=max(low(x),low(y)),min(high(x),high(y))
            if L>U:
                return
            s+=L
            t+=U
        if full:
            if t<=0:
                return
            # [s,t] must intersect [Aa/u,Ab/u] and [u Ba,u Bb]
            # pairwise, for positive calibration u. Store bounds on u^2.
            left=max(left,(A*a/t)**2)
            right=min(right,(t/(B*a))**2)
            if s>0:
                left=max(left,(s/(B*b))**2)
                right=min(right,(A*b/s)**2)
        if left>right:
            return
    return left,right


def optimize(data,full):
    lo,hi=Q(0),Q(1,2)
    assert feasible(data,hi,full)
    for i in range(30):
        m=(lo+hi)/2
        if feasible(data,m,full):
            hi=m
        else:
            lo=m
    l,r=feasible(data,hi,full)
    return lo,hi,l,r


def run(name,tab):
    data=system(tab)
    worst=max((abs(x-y)/(abs(x)+abs(y)),k,j,x,y)
              for k,(_,_,row) in enumerate(data[1])
              for j,(x,y) in enumerate(row))
    err,k,j,x,y=worst
    print(name,"opposite %.9f"%err,"at",format(k,"04b"),"split",j,
          "%.10g %.10g"%(x,y))
    for full in (False,True):
        lo,hi,x,y=optimize(data,full)
        print("full" if full else "quarter","%.10f %.10f [%.9f,%.9f]"%
              (lo,hi,sqrt(x),sqrt(y)))


def self_test():
    m=[(Q(1),Q(1)),(Q(-2),Q(-2)),(Q(4),Q(4))]
    data=([Q(2)],[(Q(6),Q(3,2),m)])
    assert feasible(data,0,True)==(4,4)
    m[0]=(Q(2),Q(2))
    assert not feasible(data,0,True) and feasible(data,0)==(4,4)
    m[0]=(Q(1),Q(2))
    assert not feasible(data,Q(333,1000)) and feasible(data,Q(1,3))


if __name__=="__main__":
    self_test()
    for filename in sys.argv[1:]:
        table=load(filename)
        run(filename,table)
        if len(table)==9:
            run(filename+" 0000",table[:5,:5,:5,:5])
