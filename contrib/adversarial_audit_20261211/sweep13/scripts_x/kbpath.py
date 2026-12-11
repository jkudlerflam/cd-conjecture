# KB with tracing, then expand rewrite steps into single-bond moves via small BFS; output full path w1 -> w2
import sys, time
from collections import deque
cls=[c.split(',') for c in sys.argv[1].split(';')]; maxlen=int(sys.argv[2]); w1,w2=sys.argv[3],sys.argv[4]; out=sys.argv[5]
alt={}
for c in cls:
    for x in c: alt[x]=[y for y in c if y!=x]
rules={}
def reduce(w,trace=None):
    changed=True
    while changed:
        changed=False
        for i in range(len(w)):
            for l in range(2,min(maxlen,len(w)-i)+1):
                s=w[i:i+l]
                if s in rules:
                    nw=w[:i]+rules[s]+w[i+l:]
                    if trace is not None: trace.append((i,s,rules[s]))
                    w=nw; changed=True; break
            if changed: break
    return w
def add(a,b):
    a=reduce(a); b=reduce(b)
    if a==b: return False
    if a<b: a,b=b,a
    rules[a]=b; return True
for c in cls:
    m=min(c)
    for x in c:
        if x!=m: rules[x]=m
while True:
    new=0
    for l in list(rules):
        if l not in rules: continue
        r=rules.pop(l); a,b=reduce(l),reduce(r)
        if a!=b:
            if a<b:a,b=b,a
            rules[a]=b
    R=list(rules.items()); pend=[]
    for l1,r1 in R:
        for l2,r2 in R:
            for k in range(1,min(len(l1),len(l2))):
                if l1[-k:]==l2[:k] and len(l1)+len(l2)-k<=maxlen: pend.append((r1+l2[k:], l1[:-k]+r2))
    for a,b in pend:
        if add(a,b): new+=1
    if new==0: break
def bfspath(a,b):
    L=len(a); par={a:None}; q=deque([a])
    while q:
        x=q.popleft()
        if x==b: break
        for i in range(L-1):
            for y2 in alt.get(x[i:i+2],[]):
                y=x[:i]+y2+x[i+2:]
                if y not in par: par[y]=x; q.append(y)
    assert b in par; p=[b]
    while par[p[-1]] is not None: p.append(par[p[-1]])
    return p[::-1]
def expand(w):
    tr=[]; nf=reduce(w,tr); path=[w]; cur=w
    for i,l,r in tr:
        assert cur[i:i+len(l)]==l
        sub=bfspath(l,r)
        for s in sub[1:]: cur=cur[:i]+s+cur[i+len(l):]; path.append(cur)
    assert cur==nf; return path,nf
p1,n1=expand(w1); p2,n2=expand(w2)
print('normal forms',n1,n2)
assert n1==n2
P=p1+p2[::-1][1:]
open(out,'w').write('\n'.join(P)+'\n'); print('path moves',len(P)-1)
