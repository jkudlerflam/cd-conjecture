"""The dressed isolated-wall column computed in original physical words."""
from collections import defaultdict
from fractions import Fraction as Q
from five_holes import hops, prices
from itertools import accumulate


def word(m,holes):
    return "".join("0" if i in holes else "10" for i in range(m))


def subst(m,j,a):
    return word(m+2,list(accumulate((j-1,)+a)))


def physical(x,u):
    L=len(x)
    occ=[i for i,v in enumerate(x) if v=="1"]
    cost=Q(0)
    for i in occ:
        for d in (-2,-1,1,2):
            r=(i+d)%L
            if x[r]=="1":
                continue
            y=list(x)
            y[i],y[r]="0","1"
            if y[(r-1)%L]=="0" and y[(r+1)%L]=="0":
                yield "".join(y),-u if abs(d)==1 else 1
        if x[(i+2)%L]=="1":
            cost-=2
        if x[(i+3)%L]=="1":
            cost-=Q(2,3)
    yield x,cost+(4*u-Q(14,3))*(Q(L,2)-len(occ))+L


def test(u):
    m=39
    src=(1,1,1,1)
    f={src:Q(1,5),(1,2,1,1):Q(-2,7),(3,1,2,1):Q(1,9)}
    t=defaultdict(Q)
    for a,z in f.items():
        t[a]+=(10*u-Q(2,3)*prices(a))*z
        for b,c in hops(a):
            t[b]+=(-u if c==1 else 1)*z
    K=defaultdict(Q)
    R=defaultdict(Q)
    B=defaultdict(Q)
    for j in range(2,m-10):
        x=word(m,[j])
        for i in range(len(x)-4):
            if x[i:i+5]=="10010":
                B[x[:i]+"00000"+x[i+5:]]+=(-1)**i
        for y,c in physical(x,u):
            K[y]+=c
        for a,z in f.items():
            for y,c in physical(subst(m,j,a),u):
                R[y]+=c*z
    j=m//2
    assert K[word(m,[j])]==0
    assert B[subst(m,j,src)]==1
    for a,z in t.items():
        assert R[subst(m,j,a)]==z
    loss=sum(z*R[subst(m,j,a)] for a,z in f.items())-2*f[src]
    print(u,len(t),"output shapes, quadratic correction before b0^2",loss)


if __name__=="__main__":
    for u in (Q(7,10),Q(1),Q(2)):
        test(u)
