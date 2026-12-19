"""Check conditional turns in Z[i] with the AB intermediate after the first projection."""
from collections import defaultdict
from itertools import product
from dimer import C,D,edges,good,necklaces,put

ROW={"0A":5,"0B":3,"A0":4,"B0":5j}


def add(out,x,i,p):
    for q,v in ROW.items():
        z=put(x,i,q)
        if good(z):
            out[z]+=v*ROW[p].conjugate()


def literal(x):
    out=defaultdict(complex)
    for i,p in edges(x):
        if p not in ROW:
            continue
        add(out,x,i,p)
        y=put(x,i,"AB")
        if any(t in {"AA","BB"} for j,t in edges(y)):
            continue
        assert [j for j,t in edges(y) if t=="AB"]==[i]
        for q,v in ROW.items():
            z=put(y,i,q)
            if good(z):
                out[z]-=v*ROW[p].conjugate()
    return {k:v for k,v in out.items() if v}


def formula(x):
    out=defaultdict(complex)
    for i,p in edges(x):
        if p in ROW and (x[i-1]=="A" or x[(i+2)%len(x)]=="B"):
            add(out,x,i,p)
    return dict(out)


def path(n):
    count=0
    for word in product(D,repeat=n):
        w="".join(word)
        for i,s in product(range(n+1),C):
            x="0BA0"+w[:i]+s+w[i:]
            y=put(x,4+i,"B" if s=="A" else "A")
            out=defaultdict(complex)
            if i==0:
                out[x]+=25
                out[y]+=15
            if i==n:
                out[x]+=25
                out[y]+=20j if s=="A" else -20j
            assert literal(x)==dict(out),(x,literal(x),out)
            count+=1
    return count


if __name__=="__main__":
    print("L regular nonzero_columns")
    for L in range(5,11):
        count=hits=0
        for x in necklaces(L):
            count+=1
            out=literal(x)
            hits+=bool(out)
            assert out==formula(x),x
        print(L,count,hits)
    for n in range(8):
        print("tape length",n,"columns",path(n))
