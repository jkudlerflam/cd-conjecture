"""E3: m=4 phenomenological mixing point (tau=0.1, W=1000, lam_like D_4 = 10) at other sizes/densities, and
robustness in tau, lam."""
import sys,itertools,numpy as np; sys.path.insert(0,'.')
from effc import ground, basis
def cyc(N,m=4):
    seen=set();out=[]
    for c in itertools.product(range(N+1),repeat=m):
        if sum(c)!=N: continue
        reps=[tuple(c[(i+k)%m] for i in range(m)) for k in range(m)]
        reps+= [tuple(reversed(r)) for r in reps]
        r=min(reps)
        if r not in seen: seen.add(r);out.append(r)
    return out
jobs=[(48,4,dict(tau=0.1,W=1000,lam=10)),(32,8,dict(tau=0.1,W=1000,lam=10)),(24,6,dict(tau=0.1,W=1000,lam=10)),(24,8,dict(tau=0.1,W=1000,lam=10)),
      (32,8,dict(tau=0.3,W=1000,lam=10)),(32,8,dict(tau=0.1,W=1000,lam=3)),(32,8,dict(tau=0.1,W=0,lam=10))]
if __name__!="__main__": jobs=[]
sel=[int(a) for a in sys.argv[1:]] if len(sys.argv)>1 else range(len(jobs))
for j in sel:
    L,N,p=jobs[j]; out=[]
    for c in (cyc(N) if N<8 else [(8,0,0,0),(4,4,0,0),(4,0,4,0),(2,2,2,2),(3,3,1,1)]):
        A,_=basis(L,4,c)
        if len(A)>1_500_000: out.append((np.inf,c,'skip'));continue
        out.append((ground(L,4,c,p)[0]+N*p['tau'],c,len(A)))
    out.sort()
    print(L,N,p,' '.join(f'{"".join(map(str,c))}:{e:.4f}' for e,c,d in out[:7]),flush=True)
