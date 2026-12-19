"""Four physical letters. Check the literal first return including shifted erasures."""
from collections import defaultdict
from itertools import product

C="AB"
D="01"
BAD={"AA","AB","BB"}
U={"B0":-3,"A1":2}
V={"0A":-3,"1B":2}


def edges(x):
    for i,c in enumerate(x):
        yield i,c+x[(i+1)%len(x)]


def put(x,i,s):
    a=list(x)
    for j,c in enumerate(s):
        a[(i+j)%len(x)]=c
    return "".join(a)


def good(x):
    return all(p not in BAD for _,p in edges(x))


def necklaces(n):
    def gen(x):
        if len(x)==n:
            if good(x) and all(x<=x[i:]+x[:i] for i in range(n)):
                yield x
            return
        for c in D+C:
            if not x or x[-1]+c not in BAD:
                yield from gen(x+c)
    yield from gen("")


def literal(x):
    out=defaultdict(int)
    for i,p in edges(x):
        for pair,row in (("AA",U),("BB",V)):
            if p not in row:
                continue
            for q,a in row.items():
                z=put(x,i,q)
                if good(z):
                    out[z]+=2*a*row[p]
            y=put(x,i,pair)
            price=sum(t in ("AA","BB") for j,t in edges(y))
            assert price in (1,2)
            for j,t in edges(y):
                if t!=pair:
                    continue
                for q,a in row.items():
                    z=put(y,j,q)
                    if good(z):
                        out[z]-=(2//price)*a*row[p]
    return {k:v for k,v in out.items() if v}


def contacts(x):
    for i in range(len(x)):
        w=(x+x)[i:i+3]
        if w[2]=="A" and w[:2] in U:
            yield i,{p+"A":v for p,v in U.items()}
        if w[0]=="B" and w[1:] in V:
            yield i,{"B"+p:v for p,v in V.items()}


def reduced(x):
    out=defaultdict(int)
    for i,row in contacts(x):
        for q,a in row.items():
            y=put(x,i,q)
            if good(y):
                out[y]+=a*row[(x+x)[i:i+3]]
    return {k:v for k,v in out.items() if v}


def check(n):
    count=hits=shared=truncated=0
    for x in necklaces(n):
        count+=1
        assert literal(x)==reduced(x),x
        for i,p in edges(x):
            if p!="BA" or x[i-1]!="0" or x[(i+2)%n]!="0":
                continue
            for j,row in [(i-1,U),(i+1,V)]:
                hits+=1
                col={put(x,j,q):a for q,a in row.items() if good(put(x,j,q))}
                truncated+=len(col)<2
                shared+=x[(j+2)%n] in C and x[j-1] in C
                for y in col:
                    corner=[(k,v) for k,v in contacts(y)
                            if k==(i-1 if row is U else i)%n
                            and (("A1A" in v)==(row is U))]
                    assert len(corner)==1
                    k,v=corner[0]
                    img={put(y,k,p):a for p,a in v.items() if good(put(y,k,p))}
                    assert img==col
    print(n,count,hits,shared,truncated)


def paths(n):
    count=0
    for word in product(D,repeat=n):
        w="".join(word)
        for i,s in product(range(n+1),C):
            x="0BA0"+w[:i]+s+w[i:]
            assert good(x) and not literal(x),x
            count+=1
    print("tape length",n,"head positions incl species and data",count)


if __name__=="__main__":
    print("L regular marked_sides shared_guard truncated_release")
    for L in range(5,11):
        check(L)
    for n in range(8):
        paths(n)
