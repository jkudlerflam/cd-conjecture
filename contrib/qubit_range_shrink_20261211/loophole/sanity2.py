import numpy as np, time, sys
from feas import *
def cls(words,l):
    V=np.zeros((2**l,len(words)))
    for j,w in enumerate(words): V[int(w,2),j]=1
    return V
V=cls(['0001','1001','1101'],4)
for r in [5,6]:
    t=time.time(); rel,X,A,m=residual(V,4,r,return_sol=True); print('d3 l4 thermo r',r,'max rel res %.2e'%rel.max(),'%.1fs'%(time.time()-t),flush=True)
    if r==6:
        rng=np.random.default_rng(0); hc=rng.normal(size=81)+1j*rng.normal(size=81)
        q=X[:4**r,:]@hc; Q=q.reshape(2**r,2**r); hb=hc.reshape(9,9)
        print(ring_check(V,4,r,Q,hb,[2,3,4]))
