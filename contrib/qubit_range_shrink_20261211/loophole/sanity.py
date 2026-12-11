import numpy as np, time
from feas import *
rng=np.random.default_rng(1)
def cls(words,l):
    V=np.zeros((2**l,len(words)))
    for j,w in enumerate(words): V[int(w,2),j]=1
    return V
tests=[('d2 l1 trivial',np.eye(2),1,[1,2,3]),
       ('d2 l2 {00,10}',cls(['00','10'],2),2,[2,3,4]),
       ('d2 noisy l2',np.array([[1,0],[0,1/np.sqrt(3)],[0,1/np.sqrt(3)],[0,1/np.sqrt(3)]]),2,[2,3,4]),
       ('d3 l2 3 words 00,01,10',cls(['00','01','10'],2),2,[3,4,5]),
       ('d3 l3 000,001,010',cls(['000','001','010'],3),3,[4,5,6]),
       ]
for name,V,l,rs in tests:
    for r in rs:
        t=time.time(); rel=residual(V,l,r); print(name,'r',r,'max rel res %.2e'%rel.max(),'%.1fs'%(time.time()-t),flush=True)
