"""Integer and exact rational checks for the two-sided guard calculation."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import defaultdict
from guards import regular, permitted, active, pair, replace
from math import gcd

r = F(4,5)
c = 1/(1+r)


def inv(M):
    n = len(M)
    A = [[F(t) for t in row]+[F(i==j) for j in range(n)] for i,row in enumerate(M)]
    for i in range(n):
        pivot = A[i][i]
        assert pivot>0
        A[i] = [a/pivot for a in A[i]]
        for j in range(n):
            if j!=i:
                q = A[j][i]
                A[j] = [x-q*y for x,y in zip(A[j],A[i])]
    return [row[n:] for row in A]


def quad(x,A,y):
    return sum(u*sum(a*v for a,v in zip(row,y)) for u,row in zip(x,A))


@lru_cache(None)
def metric(n):
    G = inv([[(2 if i==j else -r if abs(i-j)==1 else 0)/(1-r*r)
              for j in range(n)] for i in range(n)])
    u = [(-1)**i for i in range(n)]
    v = [sum(a*y for a,y in zip(row,u)) for row in G]
    a = quad(u,G,u)
    return [[G[i][j]-v[i]*v[j]/a for j in range(n)] for i in range(n)]


def reward(k):
    if k==1:
        return F(0)
    H = metric(k-2)
    return 2*c*(k-1)-4*c*c*sum(map(sum,H))


def add_row(rows,key,variable,q):
    rows[key][variable]+=q


def rank_kernel(L):
    """Exact homogeneous elimination with fast variables ordered first."""
    R = ["".join(x) for x in product("01AB",repeat=L) if regular("".join(x))]
    # Simultaneously require T0 v = x and T1 v + T0 u = y on charged rows.
    # Remove x and y by differences. Test the whole possible v projection.
    row = defaultdict(lambda:defaultdict(int))
    for x in R:
        for i in range(L):
            a = pair(x,i)
            if a in ("0A","A0"):
                h = replace(x,i,"BB")
                add_row(row,(0,h,i),("v",x),1)
                add_row(row,(1,h,i),("u",x),1)
            if a=="A0":
                add_row(row,(1,replace(x,i,"BA"),i),("v",x),1)
    pivots = {}
    for stage,h in sorted({(a,b) for a,b,i in row}):
        edges = active(h)
        for i in edges[1:]:
            p = row[stage,h,i].copy()
            for k,x in row[stage,h,edges[0]].items():
                p[k]-=x
            while True:
                p = {k:x for k,x in p.items() if x}
                if not p:
                    break
                v = min(p)
                if v not in pivots:
                    f = gcd(*p.values())
                    pivots[v] = {k:x//f for k,x in p.items()}
                    break
                a,b = p[v],pivots[v][v]
                p = defaultdict(int,((k,b*x) for k,x in p.items()))
                for k,x in pivots[v].items():
                    p[k]-=a*x
    bad = {x for x in R if not permitted(x,1)}
    assert {k for t,k in pivots if t=="v"}==bad
    assert all(k in bad for (t,_),p in pivots.items() if t=="v" for _,k in p)
    print("L",L,"regular",len(R),"guarded",len(R)-len(bad))


def isolated(k):
    """Unreduced one-B sector. Eliminate all site amplitudes and fast guards."""
    # Charge rows BA, AB on each edge. First k variables are high words,
    # then the shared fast correction and three independent target columns.
    n = k+4
    M = [[F(0)]*n for _ in range(n)]
    for j in range(k-1):
        a = {j:1,k:(-1)**j,k+1:c}
        b = {j+1:1,k+1:-c}
        if j==0:
            b[k+2]=1
        if j==k-2:
            a[k+3]=1
        for u,v,g in ((a,a,1),(b,b,1),(a,b,-r),(b,a,-r)):
            for i,x in u.items():
                for l,y in v.items():
                    M[i][l]+=g*x*y
    I = inv([row[:k+1] for row in M[:k+1]])
    out = [[M[i][j]-quad(M[i][:k+1],I,M[j][:k+1])
            for j in range(k+1,n)] for i in range(k+1,n)]
    q = k-2
    rows = [[-2*c]*q,[1]+[0]*(q-1),[0]*(q-1)+[-1]]
    H = metric(q)
    assert out==[[quad(x,H,y) for y in rows] for x in rows]
    print("length",k,"diagonal",out[1][1],"release",out[0][1],"pass",out[1][2])


if __name__=="__main__":
    for L in range(5,9):
        rank_kernel(L)
    for k in range(3,10):
        isolated(k)
    p = F(1,3)
    m = reward(5)-4*p
    print("m",m,"p",p)
    for k in range(1,12):
        e = m+p*(k-1)-reward(k)
        print("k",k,"reward",reward(k),"cost",e)
        assert e==0 if k==5 else e>=F(1,5)
