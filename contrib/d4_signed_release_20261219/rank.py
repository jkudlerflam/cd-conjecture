"""Shortest mixed walks. Exact rational counts and two independent recursions."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from functools import lru_cache
from math import factorial, comb, prod


def cat(n):
    return comb(2*n,n)//(n+1)


def valid(a):
    return all(i<j for i,j in zip(a,a[1:])) and a[:2]!=(-1,0)


@lru_cache(None)
def count(a,b):
    if a==b:
        return 1
    if any(x>y for x,y in zip(a,b)) or not valid(a):
        return 0
    return sum(count(a[:i]+(x+1,)+a[i+1:],b) for i,x in enumerate(a) if x<b[i])


@lru_cache(None)
def detwalk(a,b):
    if any(x>y for x,y in zip(a,b)):
        return 0
    total=0
    for p in permutations(range(len(a))):
        d=[b[j]-x for j,x in zip(p,a)]
        if min(d)<0:
            continue
        parity=sum(x>y for x,y in combinations(p,2))
        total+=(-1)**parity*(factorial(sum(d))//prod(map(factorial,d)))
    return total


def bridge(j,i,L):
    a=(-j,1-j)+L
    b=tuple(range(i,i+4))
    total=detwalk(a,b)
    for xy in combinations(range(L[0],i+4),2):
        t=(-1,0)+xy
        total-=detwalk(a,(-2,0)+xy)*detwalk(t,b)
    return total


def direct(n,j,i,prep):
    # All walks on (position, contacts seen), independent of leg counts.
    limit=4*j+8*i+6
    layer=[{} for _ in range(limit+1)]
    for r,s in combinations(range(2,n+2),2):
        layer[r+s-2][((0,1,r,s),0)]=prep(r,s)
    total=0
    for l,paths in enumerate(layer):
        for (a,mask),v in paths.items():
            p,q,r,s=a
            if mask==3 and (p,q)==(0,1) and l+r+s-2<=limit:
                assert l+r+s-2==limit
                total+=v*prep(r,s)
            if l==limit:
                continue
            for axis in range(4):
                for step in (-1,1):
                    b=a[:axis]+(a[axis]+step,)+a[axis+1:]
                    if not valid(b) or b[0]<-n-1 or b[3]>n+1:
                        continue
                    hit=1 if b[:2]==(-j,1-j) else 2 if b[:2]==(i,i+1) else 0
                    key=(b,mask|hit)
                    layer[l+1][key]=layer[l+1].get(key,0)+v
    return total


def table(n,k,endpoint=False):
    delta=Q(1,24*(n+2)**2)
    m=Q(1,2)+3*delta
    z1=m+delta
    z2=2*m+Q(1,4)+2*delta
    d=4*m
    if endpoint:
        d,z1,z2=Q(1),Q(1,3),Q(2,3)
    # Price in units where the four-particle inverse costs one per vertex.
    @lru_cache(None)
    def prep(r,s):
        if r>=s or r<1:
            return 0
        return (d/z2)*((d/z1)**s*(r==1)+prep(r-1,s)+prep(r,s-1))

    @lru_cache(None)
    def emit(a):
        if not valid(a):
            return 0
        p,q,r,s=a
        total=prep(r,s) if (p,q)==(0,1) else 0
        for l,x in enumerate(a):
            origin=(0,1,2,3)[l]
            if x!=origin:
                total+=emit(a[:l]+(x+(1 if x<origin else -1),)+a[l+1:])
        return total

    def entry(j,i):
        T=0
        for c in combinations(range(2,i+4),2):
            a=(-j,1-j)+c
            b=tuple(range(i,i+4))
            ways=bridge(j,i,c)
            assert ways==count(a,b)
            source=0
            for start in combinations(range(2,c[1]+1),2):
                if start[0]>c[0]:
                    continue
                ell=sum(c)-sum(start)
                source+=prep(*start)*comb(2*j-1+ell,ell)*detwalk(start,c)
            source*=cat(j)-cat(j-1)
            assert source==emit((-j,2-j)+c)
            T+=source*ways
        # Both time directions. The coefficient of w^(4j+8i+6)
        # in the original price units also carries d^(-4j-8i-11).
        result=2*T*emit(tuple(range(i,i+4)))
        if n<=4:
            assert result==direct(n,j,i,prep)
        return result
    return [[entry(j,i) for i in range(1,k+1)] for j in range(3,n+2)]


def rank(A):
    r=0
    for j in range(len(A[0])):
        pivot=next((l for l in range(r,len(A)) if A[l][j]),None)
        if pivot is None:
            continue
        A[r],A[pivot]=A[pivot],A[r]
        for l in range(r+1,len(A)):
            ratio=A[l][j]/A[r][j]
            A[l]=[x-ratio*y for x,y in zip(A[l],A[r])]
        r+=1
    return r


if __name__=="__main__":
    for n,k in [(4,2),(6,4),(8,6),(23,4)]:
        A=table(n,k)
        for i,col in enumerate(zip(*A),1):
            poly=[x*(2*j-1)*prod(range(j+1,j+i+3))*prod(range(j+2,j+i+4))
                  /((cat(j)-cat(j-1))*cat(j)) for j,x in enumerate(col,3)]
            for _ in range(4*i+5):
                poly=[b-a for a,b in zip(poly,poly[1:])]
            if poly:
                assert min(poly)>0 and len(set(poly))==1
        assert rank(A)==k
        print(n,"bits,",n-1,"rows,",k,"columns, rank",k)
