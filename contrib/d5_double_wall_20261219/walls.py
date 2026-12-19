"""Cyclic-word check of the five-letter double wall. NumPy only."""
from functools import lru_cache
from itertools import product
from collections import Counter, defaultdict
import numpy as np

LETTERS = "01ABW"
D = "01"
C = "AB"
HARD = {"AB","WA","BW"}
MEDIUM = {"AA","BA","BB"}
V = (("WW","AA",1),("WW","BB",1),("AW","BA",2))


def edges(word):
    for i,x in enumerate(word):
        yield i,x+word[(i+1)%len(word)]


def put(word,i,pair):
    w=list(word)
    w[i],w[(i+1)%len(w)]=pair
    return "".join(w)


def ok(word, forbidden):
    return all(x not in forbidden for i,x in edges(word))


def regular(word):
    return ok(word,HARD|MEDIUM)


def changes(word,table):
    for i,p in edges(word):
        for a,b,t in table:
            if p==a:
                yield put(word,i,b), t
            if p==b:
                yield put(word,i,a), t.conjugate()


@lru_cache(maxsize=32768)
def inverse(word):
    """Restricted intermediate matrix. Include all overlapping mix moves."""
    choices = [word]
    columns = []
    for x in choices:
        col=defaultdict(float)
        col[x]=sum(p in MEDIUM for i,p in edges(x))
        for y,t in changes(x,[("AA","BB",-.75)]):
            if ok(y,HARD):
                col[y]+=t
                if y not in choices:
                    choices.append(y)
        columns.append(col)
    mat=np.array([[c[x] for c in columns] for x in choices],float)
    assert np.allclose(mat,mat.T)
    return list(zip(choices,np.linalg.solve(mat,np.eye(len(mat))[0])))


def reduced(x):
    counts=Counter(p for _,p in edges(x))
    col=defaultdict(float)
    col[x]=5*x.count("W")-2*counts["WW"]-4*counts["WB"]
    for y,a in changes(x,V):
        if ok(y,HARD):
            assert not regular(y)
            for z,b in inverse(y):
                for out,c in changes(z,V):
                    if regular(out):
                        col[out]-=a*b*c
    return col


def runs(x):
    for j,b in enumerate(x):
        if b!="W" or x[j-1]=="W":
            continue
        k=1
        while x[(j+k)%len(x)]=="W":
            k+=1
        yield j,k,x[j-1],x[(j+k)%len(x)]


def formula(x):
    if x=="W"*len(x):
        return 3*len(x)
    p=0
    for i,k,l,r in runs(x):
        a=(l=="A")+(r=="B")
        if k==1:
            p+=5 if a==0 else 1
        elif k==2:
            p+=4-32/55 if a==1 else 0
        else:
            p+=3*k+2-4*a-((2-a)+a*32/55)
    return p


def code(x):
    return (regular(x) and x!="W"*len(x) and
            all(k==2 and (l=="A")== (r=="B") for _,k,l,r in runs(x)))


def necklaces(n):
    def gen(w):
        if len(w)==n:
            if w[-1]+w[0] not in HARD|MEDIUM and all(w<=w[i:]+w[:i] for i in range(1,n)):
                yield w
        else:
            for b in LETTERS:
                if not w or w[-1]+b not in HARD|MEDIUM:
                    yield from gen(w+b)
    yield from gen("")


def check(n):
    size=allowed=0
    error=0
    for x in necklaces(n):
        size+=1
        c=reduced(x)
        val=formula(x)
        assert (val==0)==code(x) and (val==0 or val>=1)
        allowed+=int(code(x))
        c[x]-=val
        error=max(error,max(map(abs,c.values())))
        assert error < 1e-12,(x,dict(c))
    print(n,size,allowed,error)


if __name__=="__main__":
    print("L regular_necklaces code_necklaces max_error")
    for n in range(5,10):
        check(n)
