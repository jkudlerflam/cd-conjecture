import numpy as np, time, sys
from feas import *
rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 0)
d,l,r=map(int,sys.argv[1:4])
for t in range(5):
    V,_=np.linalg.qr(rng.normal(size=(2**l,d))+1j*rng.normal(size=(2**l,d)))
    t0=time.time(); f,k=deficiency(V,l,r); print(d,l,r,'random V: f=%.3e  deficient dirs=%d of %d (%.1fs)'%(f,k,d**4,time.time()-t0),flush=True)
