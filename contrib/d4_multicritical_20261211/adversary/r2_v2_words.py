import itertools
def red(c):
    w=[]
    for x in c:
        if x==0: continue
        if w and w[-1]==x: w.pop()
        else: w.append(x)
    return tuple(w)
def par(c): return tuple(sum(1 for x in c if x==a)%2 for a in (1,2,3))
st=range(4)
breakers=set(); allowed=0
for (x,y,u,v) in itertools.product(st,repeat=4):
    if (x,y)==(u,v): continue
    if par((x,y))!=par((u,v)): continue
    allowed+=1
    # does |xy><uv| at some position change reduced word of some config?
    bad=False
    for L in [4,5]:
        for c in itertools.product(st,repeat=L):
            for j in range(L-1):
                if (c[j],c[j+1])==(u,v):
                    n=list(c); n[j]=x; n[j+1]=y
                    if red(n)!=red(c): bad=True;break
            if bad:break
        if bad:break
    if bad: breakers.add((x,y,u,v))
print("Z2^3-allowed off-diagonal 2-site basis ops:",allowed)
print("word-breaking ones:",sorted(breakers))
# count reduced words of length n
from collections import Counter
for L in [5,6,7]:
    cnt=Counter(len(red(c)) for c in itertools.product(st,repeat=L))
    words=set(red(c) for c in itertools.product(st,repeat=L))
    print(L, len(words), {n:sum(1 for w in words if len(w)==n) for n in range(L+1)})
