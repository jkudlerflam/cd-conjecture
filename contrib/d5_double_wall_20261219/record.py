"""Explicit high graphs, record penalty and protected half releases."""
from functools import lru_cache
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from walls import HARD, edges, changes, put, necklaces, regular, runs, code, formula, D

V0 = (("0W","AB",1), ("W1","AB",1))
LAM = F(99,100)
A = 1/(2-LAM**2)
B = 2/(4-LAM**2)
C0 = (2-LAM**2)/(6-5*LAM**2)
P = F(188,55)
RHO = P/(A-B)
MIX = (("BW","WA",float(LAM)),)


@lru_cache(maxsize=50000)
def high(x):
    states=[x]
    cols=[]
    for y in states:
        col=defaultdict(float)
        col[y]=sum(p in HARD for i,p in edges(y))
        for z,c in changes(y,MIX):
            if z not in states:
                states.append(z)
            col[z]+=c
        cols.append(col)
    mat=np.array([[col[y] for col in cols] for y in states])
    assert len(states)<=4 and np.allclose(mat,mat.T)
    return list(zip(states,np.linalg.solve(mat,np.eye(len(states))[0])))


def column(x):
    out=defaultdict(float)
    for i,p in edges(x):
        if p not in ("0W","W1"):
            continue
        for r in ("0W","W1"):
            y=put(x,i,r)
            if regular(y):
                out[y]+=float(A)
        start=put(x,i,"AB")
        for y,c in high(start):
            for z,b in changes(y,V0):
                if regular(z):
                    out[z]-=c*b
    return out


def test(n):
    count=clean=shared=0
    worst=0
    for x in necklaces(n):
        count+=1
        out=column(x)
        bad=sum(k!=2 or ((l=="A")!=(r=="B")) for j,k,l,r in runs(x))
        if x=="W"*n:
            bad=1
        s=0
        for j,k,l,r in runs(x):
            if k==2 and l in D and r in D:
                s+=int(l=="0" and x[j-2]=="W")
                s+=int(r=="1" and x[(j+3)%n]=="W")
        if not bad and not s:
            clean+=1
            worst=max(worst,max(map(abs,out.values()),default=0))
            assert worst < 1e-11,(x,out)
        if not bad and s:
            shared+=1
            assert out[x]>=s*float(A-C0)-1e-12
            assert all(y==x or not code(y) or abs(v)<1e-12 for y,v in out.items())
        assert sum(abs(v) for v in out.values())<=36*bad+18*s+1e-10
    print(n,count,clean,shared,worst)


def release():
    for n in range(2,6):
        for left in ["01","10"]:
            for right in ["01","10"]:
                for w,add in [("A1WWB",0),("B0WWB",A-B),("AWW0B",0),("AWW1A",A-B)]:
                    x=left+w+right+"0"*n
                    assert regular(x) and abs(formula(x)-P)<1e-12
                    col=column(x)
                    col[x]-=add
                    assert max(map(abs,col.values())) < 1e-12,(x,col)
    p=P
    q=p+(A-B)*RHO
    assert q==2*p and 1-4*RHO*(1-A)>0 and A>C0
    print('rho',RHO,'bad margin',1-4*RHO*(1-A),'shared lower',RHO*(A-C0))
    # Squared radii, with each soft release amplitude one.
    l=[q,p]
    r=[p,q]
    weights=[[x*y/p**2*(1/x+1/y)**2 for y in r] for x in l]
    assert weights[0][0]==weights[1][1]>weights[1][0]==weights[0][1]
    ratio=(weights[0][0]-weights[0][1])/(weights[0][0]+weights[0][1])
    assert ratio==F(1,17)
    print("half costs",p,q,"matched record contrast",ratio,float(ratio))


if __name__=="__main__":
    print("length regular unshared shared max_error")
    for L in range(5,10):
        test(L)
    release()
