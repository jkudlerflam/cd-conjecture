"""Low bond terms after the two contact eliminations."""
from collections import Counter,defaultdict
import numpy as np
from gates import U,T,DELTA,Z,C,D,code,regular,edges,changes,put,outer,price,first,near,error

LEG_MASS=4
J=np.sqrt(2)
MOVES = [("1A","1W",J),("B0","W0",J)]
for k,d in enumerate(D):
    y=D[1-k]
    MOVES.extend([("A"+d,d+"A",-T*(-1)**k), ("B"+d,d+"B",-T),
                  ("A"+d,y+"B",1), ("B"+d,y+"A",-(-1)**k)])


def clean(col):
    return {k:v for k,v in col.items() if abs(v)>1e-10}


def linear(x):
    col=defaultdict(complex)
    for i,p in edges(x):
        if not (x[i-1] in C or x[(i+2)%len(x)] in C):
            continue
        if p=="AW":
            for q,w in U.items():
                y=put(x,i,q)
                if regular(y):
                    col[y]+=2*w.conjugate()
        if p in U:
            y=put(x,i,"AW")
            if regular(y):
                col[y]+=2*U[p]
    return clean(col)


def low(x):
    pairs=Counter(p for i,p in edges(x))
    mobile=x.count("A")+x.count("B")-pairs["AW"]-pairs["WB"]
    out=outer(x,U,True)
    out[x]+=(LEG_MASS-1)*mobile+2*(pairs["WW"]-pairs["AW"])+2*T*near(x,1.e25)
    for y,w in changes(x,MOVES):
        if regular(y):
            out[y]+=w
    return clean(out)


def neutral(x,selected=False):
    if not code(x):
        return False
    n=len(x)
    for i,d in enumerate(x):
        if d=="A":
            if (x+x)[i:i+4]!="AWWB":
                return False
            a,b=x[i-1],x[(i+4)%n]
            if x[i-2] not in D or x[(i+5)%n] not in D:
                return False
            if selected and (a!="1" or b!="0"):
                return False
        if d=="B" and (x+x)[n+i-3:n+i+1]!="AWWB":
            return False
        if d=="W" and x[i-1] not in "AW":
            return False
    return True


def release(y):
    # Inverse image of a single correct marker, indexed by first move
    for i in range(len(y)):
        for out,u in [("A1WWB0",T),("B0WWB0",-1),("1AWW0B",-T),
                      ("1AWW1A",-1),("1WWWB0",J),("1AWWW0",J)]:
            if (y+y)[i:i+6]==out:
                s=(y+y)[i:i+len(y)]
                z="1AWWB0"+s[6:]
                if neutral(z,True):
                    yield (z[-i:]+z[:-i] if i else z),u


def test(x,verbose=False):
    assert neutral(x,True) and not linear(x)
    hs=low(x)
    assert len(hs)==6*x.count("A"),(x,hs)
    src=defaultdict(complex)
    back=defaultdict(complex)
    for y,v in hs.items():
        r=first(y,False)
        p=price(y)+r[y].real
        assert error(r,{y:r[y]})<1e-9 and not linear(y),(y,r,linear(y))
        assert p>0
        k=low(y)
        for z,w in k.items():
            if code(z):
                src[z]+=w*v/p
            for u,h in release(z):
                a=price(z)+first(z,False)[z].real
                back[u]+=h*w*v/(a*p)
        if verbose:
            print(y,v,round(p,6),k[y],{z:w for z,w in k.items() if code(z)},list(release(y)))
    if verbose:
        print("out",clean(src),clean(back))
    return clean(src),clean(back)



def expected(x):
    mu1=T*T+2*J**2/7
    d=(T*T+T**4)/16
    mu2=(2*LEG_MASS+2*T)*d+6*J**2/49
    f=x.count("A")
    src={x:mu1*f}
    for i in range(len(x)):
        if (x+x)[i:i+6]!="1AWWB0":
            continue
        m=T*(1+T*T)/4
        h=T*T/2
        for s,c in [("A1WW1A",-m),("A1WW0B",-h),("B0WW1A",h),("B0WW0B",m)]:
            w=s+(x+x)[i+6:i+len(x)]
            src[w[-i:]+w[:-i] if i else w]=c
    empty=sum((x+x)[i:i+4]=="B01A" for i in range(len(x)))
    return src,{x:mu2*f+2*T*d*empty}


def wrong(x):
    assert neutral(x) and not linear(x)
    hs=low(x)
    assert all(not code(y) for y in hs)
    for y in hs:
        support={y}|set(clean(first(y,False)))
        for w in support:
            assert not any(code(u) for u in linear(w)),(x,y,w)
            assert not any(neutral(u) and u!=x for u in low(w)),(x,y,w)
            assert not any(u in hs and u!=y for u in clean(first(w,False))),(x,y,w)
            assert set(clean(first(w,False))) <= support,(x,y,w)


if __name__=="__main__":
    from argparse import ArgumentParser
    from itertools import product
    parser=ArgumentParser()
    parser.add_argument("--mass",type=float,default=4,
                        help="scalar energy per leg in the paired return")
    LEG_MASS=parser.parse_args().mass
    worst=count=0
    bits=["".join(w) for n in range(3) for w in product(D,repeat=n)]
    for a,b in product(bits,repeat=2):
        x="1AWWB0"+a+"1AWWB0"+b
        err=max(error(y,z) for y,z in zip(test(x),expected(x)))
        assert err<1e-10,(x,err)
        worst=max(worst,err)
        count+=1
    print("Selected two-marker rings",count,"max error",worst)
    count=0
    for guards in product(D,repeat=4):
        a,b,c,d=guards
        for mid in ["","0","1"]:
            x=a+"AWWB"+b+mid+c+"AWWB"+d
            wrong(x)
            count+=1
    print("Arbitrary guard rings",count,"off-diagonal neutral returns",0)
    print("One cell, two bits on either side",test("001AWWB010"))
