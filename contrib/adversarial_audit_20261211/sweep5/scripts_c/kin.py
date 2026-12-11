# independent minimal-span enumeration of N_a-conserving, residue-word-changing moves
import itertools,sys
def run(m,ok,W=20,Nmax=5,shmax=8):
    best=None;moves=[]
    pats={}
    for N in range(2,Nmax+1):
        L=[]
        def rec(c):
            if len(c)==N: L.append(tuple(c)); return
            for x in range(c[-1]+1,W):
                if ok(x-c[-1]): rec(c+[x])
        rec([0]); pats[N]=L
    for N,ps in pats.items():
        allp=set()
        for p in ps:
            for s in range(-shmax,W): allp.add(tuple(x+s for x in p))
        for a in ps:
            ra=[x%m for x in a]
            for b in allp:
                rb=[x%m for x in b]
                if sorted(ra)!=sorted(rb) or ra==rb: continue
                d=set(a)^set(b); sp=max(d)-min(d)+1
                if best is None or sp<best: best=sp;moves=[]
                if sp==best: moves.append((a,b))
    return best,moves
for name,m,ok in [('q1',4,lambda g:g>=4),('q3',3,lambda g:g>=3 and g!=4)]:
    b,mv=run(m,ok)
    print(name,b,len(mv),sorted(set(mv))[:12])
