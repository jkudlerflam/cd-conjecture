import itertools, numpy as np, sys
from scipy import sparse
from scipy.sparse.linalg import eigsh
import myed
def run_allcomp(q,L,N,J,c3):
    t,m,forb,V,moves=myed.setup(q)
    moves=list(moves); amp={'J':J*t,'J2':J*t,'Js':J*t}
    if c3: moves.append(('K3',(0,4,10),(-1,5,9))); amp['K3']=c3*J*t
    cfgs=[]
    def rec(start,cur):
        if len(cur)==N: cfgs.append(tuple(cur)); return
        for x in range(start,L):
            if cur and x-cur[-1] in forb: continue
            if cur and any(x-y in forb for y in cur): continue
            cur.append(x); rec(x+1,cur); cur.pop()
    rec(0,[]); idx={c:i for i,c in enumerate(cfgs)}
    R=[];C=[];D=[]
    for a,c in enumerate(cfgs):
        s=set(c); e=2*t*N+sum(V.get(y-x,0.0) for x,y in itertools.combinations(c,2))
        R.append(a);C.append(a);D.append(e)
        for x in c:
            for d in (m,-m):
                y=x+d
                if 0<=y<L and y not in s:
                    n=tuple(sorted(s-{x}|{y}))
                    if n in idx: R.append(idx[n]);C.append(a);D.append(-t)
        for name,ini,fin in moves:
            for (A,B) in ((ini,fin),(fin,ini)):
                for x0 in range(-12,L+12):
                    I=[x0+u for u in A]; F=[x0+u for u in B]
                    if not all(i in s for i in I): continue
                    rest=s-set(I)
                    if any(f in rest or f<0 or f>=L for f in F): continue
                    n=tuple(sorted(rest|set(F)))
                    if n in idx: R.append(idx[n]);C.append(a);D.append(-amp[name])
    H=sparse.coo_matrix((D,(R,C)),shape=(len(cfgs),)*2).tocsr()
    assert abs(H-H.T).max()<1e-10
    w,v=eigsh(H,k=1,which='SA',tol=1e-11)
    comp={}
    for c,amp_ in zip(cfgs,v[:,0]):
        key=tuple(sum(1 for x in c if x%m==r) for r in range(m)); comp[key]=comp.get(key,0)+amp_**2
    top=sorted(comp.items(),key=lambda kv:-kv[1])[:5]
    return w[0]/t,len(cfgs),top
L=int(sys.argv[1]);N=int(sys.argv[2])
for J in (0.1,0.25):
    for c3 in (0,2/3,-2/3):
        E,n,top=run_allcomp(1,L,N,J,c3)
        print(L,N,J,round(c3,3),n,round(E,6),[(k,round(p,3)) for k,p in top],flush=True)
