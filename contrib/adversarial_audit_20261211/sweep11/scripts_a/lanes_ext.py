"""Own re-implementation of the two-lane first-order class with an extended value set.
Labels = particle numbers of runs. Starting objects: top-lane blocks ('T') or double blocks ('D', label=2k).
Reports any model that is mobile (all labels) AND protected (all pairs)."""
import itertools, sys, json
from collections import deque
from multiprocessing import Pool
INF=10**6
VALS=[int(v) if v!='inf' else INF for v in sys.argv[1].split(',')]
KIND=sys.argv[2]  # 'T' or 'D'
KS=tuple(int(x) for x in sys.argv[3].split(','))
sw={0:0,1:2,2:1,3:3}
ORB={};orbits=[]
for x in range(4):
    for y in range(4):
        if (x,y) in ORB: continue
        o=len(orbits);s={(x,y),(y,x),(sw[x],sw[y]),(sw[y],sw[x])}
        for p in s: ORB[p]=o
        orbits.append(s)
NO=len(orbits)
OI=[[ORB[(x,y)] for y in range(4)] for x in range(4)]
def en(c,e): return sum(e[OI[c[j]][c[j+1]]] for j in range(len(c)-1))
def nbrs(c,mv):
    L=len(c)
    for i in range(1,L-1):
        x=c[i]
        if mv[0] and x in (1,2):
            n=list(c);n[i]=3-x;yield tuple(n)
        if i+1<L-1:
            y=c[i+1]
            for lane in (0,1):
                if mv[1] and ((x>>lane)&1)!=((y>>lane)&1):
                    n=list(c);n[i]=x^(1<<lane);n[i+1]=y^(1<<lane);yield tuple(n)
                if mv[2] and ((x>>lane)&1)!=((y>>(1-lane))&1):
                    n=list(c);n[i]=x^(1<<lane);n[i+1]=y^(1<<(1-lane));yield tuple(n)
def comp(s,e,mv,cap=30000):
    E0=en(s,e)
    if E0>=INF//2: return None
    seen={s};q=deque([s])
    while q:
        c=q.popleft()
        for n in nbrs(c,mv):
            if n not in seen and en(n,e)==E0:
                seen.add(n);q.append(n)
                if len(seen)>cap: return seen
    return seen
def runs(c):
    R=[];cur=0;inr=False
    for x in c:
        if x: cur+=(x&1)+(x>>1);inr=True
        elif inr: R.append(cur);cur=0;inr=False
    if inr:R.append(cur)
    return R
lt=1 if KIND=='T' else 3
w=1 if KIND=='T' else 2
def test(args):
    e,mv=args
    for k in KS:
        L=k+6;s=[0]*L
        for j in range(k): s[2+j]=lt
        C=comp(tuple(s),e,mv)
        if C is None: return None
        t=[0]*L
        for j in range(k): t[3+j]=lt
        if tuple(t) not in C: return ('immobile',)
    out=[]
    for a,b in itertools.combinations(KS,2):
        L=a+b+8;s=[0]*L
        for j in range(a): s[2+j]=lt
        for j in range(b): s[4+a+j]=lt
        C=comp(tuple(s),e,mv)
        if C is None: return None
        ex=False
        for c in C:
            R=runs(c)
            if len(R)>=3: return ('mobile_unprot',)
            if len(R)==2:
                if sorted(R)!=sorted([w*a,w*b]): return ('mobile_unprot',)
                if R==[w*b,w*a]: ex=True
        out.append(ex)
    return ('MOBILE_PROTECTED',e,mv,out)
def gen():
    for vals in itertools.product(VALS,repeat=NO-1):
        e=(0,)+vals
        if e[ORB[(0,lt)]]>=INF or e[ORB[(lt,lt)]]>=INF: continue
        for mv in itertools.product((0,1),repeat=3):
            if not mv[1] and not mv[2]: continue
            yield (e,mv)
if __name__=='__main__':
    st={};hits=[]
    with Pool() as p:
        for r in p.imap_unordered(test,gen(),chunksize=200):
            k='none' if r is None else r[0]; st[k]=st.get(k,0)+1
            if r and r[0]=='MOBILE_PROTECTED': hits.append(r)
    print(VALS,KIND,KS,st); print('hits',len(hits))
    for h in hits[:20]: print(h)
