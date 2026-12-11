# independent ED of the s=1 word model (open chain), bitmask enumeration, generic move application
import sys, itertools, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
def setup(q):
    if q==1:
        t=1.0; m=4; forb={1,2,3}
        V={4:-2.0,5:10/3-16/3,6:14/3-20/3,7:-2.0}
        moves=[('J',(0,5),(1,8)),('J',(0,5),(-3,4)),('J2',(0,6),(-2,4))]
    else:
        t=128/3; m=3; forb={1,2,4}
        V={3:-2*t,5:-2*t,7:-2*t}   # V8 = 8-8 = 0
        moves=[('J',(0,5),(2,9)),('J',(0,5),(-4,3)),('Js',(0,5),(-1,6))]
    return t,m,forb,V,moves
def allowed(occ,forb):
    s=set(occ)
    return all((x+d) not in s for x in occ for d in forb)
def run(q,L,comp,J,extra=None,k=1):
    t,m,forb,V,moves=setup(q); N=sum(comp)
    # enumerate configs
    cfgs=[]
    def rec(start,cur,cnt):
        if len(cur)==N: cfgs.append(tuple(cur)); return
        for x in range(start,L):
            if cur and x-cur[-1] in forb: continue
            if cur and any(x-y in forb for y in cur): continue
            r=x%m
            if cnt[r]>=comp[r]: continue
            cnt[r]+=1; cur.append(x); rec(x+1,cur,cnt); cur.pop(); cnt[r]-=1
    rec(0,[],[0]*m)
    idx={c:i for i,c in enumerate(cfgs)}
    R=[];C=[];D=[]
    amp={'J':J*t,'J2':J*t,'Js':J*t}
    if extra: 
        for name,ini,fin,a in extra: moves=moves+[(name,ini,fin)]; amp[name]=a*t
    for a,c in enumerate(cfgs):
        s=set(c)
        e=2*t*N+sum(V.get(y-x,0.0) for x,y in itertools.combinations(c,2))
        R.append(a);C.append(a);D.append(e)
        # single hops +-m
        for x in c:
            for d in (m,-m):
                y=x+d
                if 0<=y<L and y not in s:
                    n=tuple(sorted(s-{x}|{y}))
                    if allowed(n,forb) and n in idx: R.append(idx[n]);C.append(a);D.append(-t)
        # pattern moves fwd and reverse, anchored at every x
        for name,ini,fin in moves:
            for (A,B) in ((ini,fin),(fin,ini)):
                for x0 in range(-12,L+12):
                    I=[x0+u for u in A]; F=[x0+u for u in B]
                    if not all(i in s for i in I): continue
                    rest=s-set(I)
                    if any(f in rest or f<0 or f>=L for f in F): continue
                    n=tuple(sorted(rest|set(F)))
                    if len(n)!=N or not allowed(n,forb): continue
                    if n not in idx: continue  # composition changed -> outside sector
                    R.append(idx[n]);C.append(a);D.append(-amp[name])
    H=sparse.coo_matrix((D,(R,C)),shape=(len(cfgs),)*2).tocsr()
    assert abs(H-H.T).max()<1e-10
    if len(cfgs)<2000: ev=np.linalg.eigvalsh(H.toarray())[:k]
    else: ev=np.sort(eigsh(H,k=k,which='SA',tol=1e-12)[0])
    return ev/t, len(cfgs)
if __name__=='__main__':
    for q,L,comp,J,ref in [(1,32,(1,1,1,1),0.1,0.43211303),(1,48,(0,3,0,3),1.0,-3.42787306),(3,36,(2,2,2),0.1,0.47408578),(1,48,(2,1,1,1),0.25,-0.41843448)]:
        ev,n=run(q,L,comp,J); print(q,L,comp,J,n,ev[0],ref,ev[0]-ref)
