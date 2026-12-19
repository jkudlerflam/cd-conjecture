"""Check infeasibility for printed rows only. Python standard library."""
from fractions import Fraction as F
from pathlib import Path


def check(c,b):
    print(float(min(c)),float(b))
    assert len(c)==5 and min(c)>F(9,10**7) and b<-F(3,10000)


eps=None
levels=[]
for line in Path(__file__).with_name("cross.txt").read_text().splitlines():
    a=line.split()
    if a[0]=="infeasible":
        if eps:
            check(c,b)
        eps=F(a[1])
        levels.append(eps)
        b=0
        c=[0]*5
    if a[0]=="mult":
        w,s=F(a[1]),F(a[3])
        assert w>=0 and abs(s)==1
        b+=w*(s+eps)
        xs=list(map(F,a[a.index("X")+1:]))
        assert len(xs)==5
        for i,x in enumerate(xs):
            c[i]+=w*(s*x-eps*abs(x))
check(c,b)
assert levels==[F(i,1000) for i in (276,239,219)]
