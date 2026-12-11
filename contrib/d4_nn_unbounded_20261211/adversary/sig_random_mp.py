"""High-precision (mpmath, 50 digits) random attack on the reflected single-rail claim |sig(T+T^T)|<=1.
Random PD rails with independent potentials/hops (sign-random) on both sides, offsets 0/1."""
import numpy as np, mpmath as mp, json
from sig_control import Tmp
rng=np.random.default_rng(9)
def rail(n):
    m=n+1; ps=rng.choice([0.2,1,5]); hs=rng.choice([0.2,0.6,1.5])
    h=np.diag(1.0+ps*rng.random(m))
    for a in range(m-1):
        t=hs*rng.uniform(0.1,1)*rng.choice([-1,1]); h[a,a+1]=h[a+1,a]=t
    w=np.linalg.eigvalsh(h).min()
    if w<=0.05: h+=(0.1-w)*np.eye(m)
    return h
out={}
for n in (2,3,4,5,6):
    hist={}
    for s in range(30):
        hL,hR=rail(n),rail(n); off=int(rng.integers(0,2))
        readL=list(range(1-off,n+1-off))[::-1]; readR=list(range(1,n+1))
        ev=Tmp(hL,hR,readL,readR); mx=max(abs(e) for e in ev)
        k=sum(1 for e in ev if e>1e-40)-sum(1 for e in ev if e<-1e-40)
        hist[k]=hist.get(k,0)+1
    out[n]=hist; print(n,hist,flush=True)
json.dump(out,open('sig_random_mp.json','w'))
