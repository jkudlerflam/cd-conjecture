"""Two real amplitudes shared across arbitrary separated moment tensors."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import exp,log,gcd
import numpy as np
from calibrate import geometries


def groups(table,orders,counts=None):
    """Each expectation appears once, including when a window is unused."""
    for loc,z in geometries(table):
        for labels in product((0,1,2),repeat=4):
            n=labels.count(2)
            if 4-labels.count(0) not in orders or n%2 or (counts and n not in counts):
                continue
            if any(a==0 and b for a,b in zip(labels,loc)):
                continue
            row=[]
            for ids in product(*[(a,a+2) if a else (0,) for a in labels]):
                val=Q(float(z[ids]))
                assert val!=0
                row.append((ids.count(3),ids.count(4),val))
            yield (loc,labels),row


def reduce_rows(rows):
    # Natural logs turn sign-consistent amplitude ratios into two directions.
    signs=set(product((-1,1),repeat=2))
    planes={}
    for key,row in rows:
        a=row[0][-1]
        for i,j,v in row:
            signs={s for s in signs if s[0]**i*s[1]**j*a*v>0}
        for i,j,v in row:
            for k,l,w in row:
                d=(i-k,j-l)
                val=abs(v/w)
                if d not in planes or val>planes[d][0]:
                    planes[d]=(val,key)
    return signs,planes


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def dual(planes):
    """Positive minimal dependencies with gcd-reduced integer weights."""
    yield ((0,0),),(1,)
    other=[key for key in planes if key!=(0,0)]
    for x,y in combinations(other,2):
        if cross(x,y)==0 and x[0]*y[0]+x[1]*y[1]<0:
            a,b=map(lambda v:abs(v[0])+abs(v[1]),(y,x))
            yield (x,y),(a//gcd(a,b),b//gcd(a,b))
    for x,y,z in combinations(other,3):
        w=(cross(y,z),cross(z,x),cross(x,y))
        if min(w)>0 or max(w)<0:
            yield (x,y,z),tuple(abs(t)//gcd(*w) for t in w)


def fit(data):
    signs,planes=reduce_rows(data)
    if not signs:
        return None
    best,n,active=Q(1),1,None
    for ds,weights in dual(planes):
        r=Q(1)
        for d,w in zip(ds,weights):
            r*=planes[d][0]**w
        m=sum(weights)
        if r>1 and r**n>best**m:
            best,n,active=r,m,ds
    # Exact rounded error enclosure by rational comparisons.
    lo,hi=Q(0),Q(1)
    for _ in range(37):
        e=(lo+hi)/2
        if ((1+e)/(1-e))**n<best:
            lo=e
        else:
            hi=e
    # Get a numerical witness at the optimal value, allowing rounding error.
    from scipy.optimize import linprog
    E=log(best)/n
    res=linprog([0.,0.],A_ub=[[-x,-y] for x,y in planes],
                b_ub=[E-log(a) for a,k in planes.values()],bounds=(None,None),
                method="highs",options={"primal_feasibility_tolerance":1e-9})
    assert res.success
    x,y=res.x
    err=max(log(a)-i*x-j*y for (i,j),(a,k) in planes.items())
    assert abs(E-err)<1.e-8
    s=max(signs)
    return float(lo),float(hi),s[0]*exp(x),s[1]*exp(y),active


def report(table):
    for orders,counts in [([1],None),([2],None),([3],None),([4],[0]),([4],[2]),([4],[4]),
                          ([4],None),([2,4],None),([1,2,3,4],None)]:
        data=list(groups(table,orders,counts))
        ans=fit(data)
        name="".join(map(str,orders))+("_K"+str(counts[0]) if counts else "")
        if ans is None:
            print(name,len(data),"sign conflict")
        else:
            lo,hi,r,s,active=ans
            print(name,len(data),f"{lo:.10f} {hi:.10f} {r:.8g} {s:.8g}",active)


def self_test():
    rows=[(0,[(0,0,Q(1)),(1,0,Q(-2)),(0,1,Q(3)),(1,1,Q(-6))])]
    lo,hi,r,s,_=fit(rows)
    assert lo==0 and hi<1.e-10 and abs(r+2)+abs(s-3)<1.e-10
    rows.append((1,[(0,0,Q(1)),(1,0,Q(-8))]))
    lo,hi,*_=fit(rows)
    assert lo<=1/3<=hi
    rows.append((2,[(0,0,Q(1)),(0,1,Q(-1))]))
    assert not fit(rows)
    # Unique triangular dependence. Error coordinate E = log(8)/3.
    rows=[(0,[(0,0,Q(1)),(1,0,Q(2))]),
          (1,[(0,0,Q(1)),(0,1,Q(2))]),
          (2,[(0,0,Q(2)),(1,1,Q(1))])]
    lo,hi,*_=fit(rows)
    assert lo<=1/3<=hi


if __name__=="__main__":
    self_test()
    print("synthetic fits passed")
