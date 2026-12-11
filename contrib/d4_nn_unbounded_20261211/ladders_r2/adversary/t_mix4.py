import sys,numpy as np; sys.path.insert(0,'.')
from effc4 import ground
p=dict(tau=1,W=10,Vp=-2,Vm=-2,X=2)
for L in (32,):
  for c in [(4,0,0,0),(2,2,0,0),(2,0,2,0),(1,1,1,1),(3,1,0,0),(2,1,1,0),(1,2,1,0)]:
    print(L,c,ground(L,c,p)[0]+4*p['tau'],flush=True)
