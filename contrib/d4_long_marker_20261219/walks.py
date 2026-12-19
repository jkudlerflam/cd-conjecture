"""Test all carrier hops and the two stationary reads on guarded words."""
from itertools import product
import numpy as np
from guards import permitted,pair,replace,groups


def moves(x):
    for i in range(len(x)):
        a,b = pair(x,i)
        if (a in "01")==(b in "01"):
            continue
        forward = a in "AB"
        u,v = (a,b) if forward else (b,a)
        d = str(int(v)^(u=="A"))
        y = replace(x,i,d+u if forward else u+d)
        if permitted(y,1):
            yield y,"hop",-1
        z = "A" if u=="B" else "B"
        y = replace(x,i,z+v if forward else v+z)
        if permitted(y,1):
            yield y,"R" if forward else "L",(2*int(v)-1)*(1 if forward else (1j if u=="A" else -1j))


def lengths(L):
    count = num = 0
    for letters in product("01AB",repeat=L):
        x = "".join(letters)
        if x!=min(x[i:]+x[:i] for i in range(L)) or not permitted(x,1):
            continue
        g = groups(x)
        full = [a for a in g if len(a)>1]
        out = list(moves(x))
        for y,t,a in out:
            assert [r for r in groups(y) if len(r)>1]==full
            assert (x,t,np.conj(a)) in list(moves(y))
        assert len(out)<=4*(len(g)-len(full))
        count += 1
        num += len(out)
    print(L,count,num)


def tape(d):
    used = 0
    for bits in product("01",repeat=d):
        w = "".join(bits)
        at = lambda s,b,j:"AAAA1"+b[:j]+s+b[j:]+"1"
        gauge = lambda s,b,j:b.translate(str.maketrans("10","01"))[:j]+b[j:] if s=="A" else b
        for j in range(d+1):
            for s,q in (("A","B"),("B","A")):
                physical = lambda a,b,k:at(a,gauge(a,b,k),k)
                x = physical(s,w,j)
                assert permitted(x,1)
                ref = [(physical(s,w,k),"hop",-1) for k in [j-1,j+1] if 0<=k<=d]
                flip = lambda k:gauge("A",w,k)
                ref.append((physical(q,flip(j),j),"R",2*int(w[j])-1 if j<d else 1))
                if j:
                    ref.append((physical(q,flip(j),j),"L",1j*(1-2*int(w[j-1]))))
                else:
                    ref.append((physical(q,w,0),"L",1j if s=="A" else -1j))
                assert sorted(moves(x))==sorted(ref),(x,list(moves(x)),ref)
                used+=1
    print("tape",d,"columns",used)


if __name__=="__main__":
    print("length guarded necklaces directed moves")
    for L in range(5,10):
        lengths(L)
    for d in range(8):
        tape(d)
