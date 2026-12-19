"""Exact small C-run charges from a common charged bond.  No third-party packages."""
from fractions import Fraction as F
from itertools import product


def high(x):
    return [i for i in range(len(x)-1) if x[i:i+2]=="AA"]


def matrix(n):
    words=["".join(w) for w in product("AB",repeat=n) if not high("".join(w))]
    form={}
    for x in words:
        for i in range(n-1):
            if x[i:i+2]!="BB":
                continue
            form[x,x]=form.get((x,x),F(0))+1
            y=x[:i]+"AA"+x[i+2:]
            cols=high(y)
            for j in cols:
                z=y[:j]+"BB"+y[j+2:]
                if not high(z):
                    form[z,x]=form.get((z,x),F(0))-F(1,len(cols))
    return words,{k:v for k,v in form.items() if v}


def positive(words,m):
    a={x:{} for x in words}
    for (x,y),v in m.items():
        assert v==m.get((y,x),0)
        if v:
            a[x][y]=v
    rank=0
    for x in words:
        d=a[x].pop(x,F(0))
        if not d:
            assert not a[x]
            continue
        assert d>0
        rank+=1
        for y,b in a[x].items():
            del a[y][x]
            for z,c in a[x].items():
                r=a[y].get(z,0)-b*c/d
                if r:
                    a[y][z]=r
                else:
                    a[y].pop(z,None)
    return rank


def test(n):
    words,m=matrix(n)
    rank=positive(words,m)
    assert len(words)-rank==n+1
    diff=[]
    for side in ("left","right"):
        lifted=m.copy()
        for (x,y),v in matrix(n-1)[1].items():
            for c in "AB":
                a,b=(c+x,c+y) if side=="left" else (x+c,y+c)
                if not high(a) and not high(b):
                    lifted[a,b]=lifted.get((a,b),0)-v
        diff.append(positive(words,lifted))
    print(n,len(words),rank,*diff)
    if n==3:
        assert m["BBA","BBA"]==m["ABB","ABB"]==F(1,2)
    if n==4:
        assert m["ABBA","ABBA"]==F(2,3)


if __name__=="__main__":
    print("run_length dimension rank left_diff_rank right_diff_rank")
    for n in range(2,14):
        test(n)
