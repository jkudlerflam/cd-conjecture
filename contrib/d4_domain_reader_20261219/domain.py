"""Exact columns in the four-letter basis 0,1=X and 2,3=Y."""
from collections import defaultdict
from itertools import product


def terms(w,g):
    for s in (0,1):
        head=(s,3-s)
        yield head,(1-s,s),(1-2*s)*w
        yield head,(1-s,1-s),g
        yield (3-s,2+s),head,-w
        yield (3-s,3-s),(1-s,2+s),(1-2*s)*g


def edges(x):
    for i,c in enumerate(x):
        yield i,(c,x[(i+1)%len(x)])


def put(x,i,p):
    y=list(x)
    y[i],y[(i+1)%len(x)]=p
    return tuple(y)


def project(x):
    n=len(x)
    if any(x[i-1]//2==x[(i+1)%n]//2!=x[i]//2 for i in range(n)):
        return None
    y=list(x)
    for i,(a,b) in edges(x):
        if a<2<=b and a==b-2:
            return None
        if b<2<=a:
            if b!=a-2:
                return None
            y[i],y[(i+1)%n]=2,0
    return tuple(y)


def lift(x):
    walls=[i for i,p in edges(x) if p==(2,0)]
    for vals in product(range(2),repeat=len(walls)):
        y=x
        for i,b in zip(walls,vals):
            y=put(y,i,(b+2,b))
        yield y


def literal(x,w,g):
    moves=defaultdict(list)
    for p,q,a in terms(w,g):
        moves[p].append((q,a))
        moves[q].append((p,a))
    out=defaultdict(int)
    for y in lift(x):
        for i,p in edges(y):
            for q,a in moves[p]:
                z=project(put(y,i,q))
                if z is not None:
                    out[z]+=a
    return {z:a for z,a in out.items() if a}


def path(x,w,g):
    n=len(x)
    out=defaultdict(int)
    for i,(s,b) in edges(x):
        if not s<2<=b:
            continue
        assert b==3-s
        if x[(i+3)%n]>=2:
            c=x[(i+2)%n]-2
            for a,d,t,u in read(w,g):
                if (a,d)==(s,c):
                    y=list(x)
                    y[i],y[(i+1)%n],y[(i+2)%n]=t,u,3-u
                    out[tuple(y)]+=amp(a,d,t,w,g)
        if x[i-2]<2:
            c=x[i-1]
            for a,d,t,u in read(w,g):
                if (t,u)==(c,s):
                    y=list(x)
                    y[i-1],y[i],y[(i+1)%n]=a,3-a,2+d
                    out[tuple(y)]+=amp(a,d,t,w,g)
    walls=sum(p==(2,0) for _,p in edges(x))
    return {z:(2**walls)*a for z,a in out.items() if a}


def read(w,g):
    for s,d in product((0,1),repeat=2):
        yield s,d,d,s
        yield s,d,1-d,1-s


def amp(s,d,t,w,g):
    if d==t:
        return -w*(-1)**(d*(1-s))
    return g if not s else -g*(-1)**d


def words(n):
    for mask in product((0,1),repeat=n):
        if any(mask[i-1]==mask[(i+1)%n]!=mask[i] for i in range(n)):
            continue
        free=[i for i in range(n) if mask[i-1]==mask[i] and
              not (mask[i]>mask[(i+1)%n])]
        for vals in product((0,1),repeat=len(free)):
            x=[2*k for k in mask]
            for i,b in zip(free,vals):
                x[i]+=b
            for i,k in enumerate(mask):
                if k and not mask[i-1]:
                    x[i]=3-x[i-1]
            x=tuple(x)
            if all(x<=x[i:]+x[:i] for i in range(1,n)):
                yield x


def check(n):
    count=entries=multi=0
    for x in words(n):
        assert project(x)==x
        count+=1
        multi+=sum(p==(2,0) for _,p in edges(x))>1
        col=literal(x,3,2)
        target=path(x,3,2)
        assert col==target,(x,col,target)
        entries+=len(col)
    print(n,count,multi,entries)


if __name__=="__main__":
    print("length orbits multi_wall_orbits nonzero_column_entries")
    for n in range(4,14):
        check(n)
