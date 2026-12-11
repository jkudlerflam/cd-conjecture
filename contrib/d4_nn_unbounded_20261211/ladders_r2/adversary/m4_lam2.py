import sys,numpy as np; sys.path.insert(0,'.')
from effc import ground
from m4_lam import cyc
for L,N,p in [(24,6,dict(tau=0.3,W=1000,lam=10)),(24,6,dict(tau=0.1,W=1000,lam=3)),(24,6,dict(tau=0.1,W=0,lam=10)),(24,6,dict(tau=1,W=1000,lam=10)),(28,6,dict(tau=0.1,W=1000,lam=10)),(28,7,dict(tau=0.1,W=1000,lam=10))]:
    out=sorted((ground(L,4,c,p)[0]+N*p['tau'],c) for c in cyc(N))
    print(L,N,p,' '.join(f'{"".join(map(str,c))}:{e:.4f}' for e,c in out[:6]),' ... single:',[f'{e:.4f}' for e,c in out if max(c)==N],flush=True)
