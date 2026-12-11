import sys,numpy as np; sys.path.insert(0,'.')
from effc import ground
L=60
for tau in (0.1,1,3,10):
  for W in (0,1000):
    p=dict(tau=tau,W=W)
    e=[(ground(L,4,c,p)[0]+2*tau)*L*L for c in ((2,0,0,0),(1,1,0,0),(1,0,1,0))]
    print(f'tau={tau} W={W} E*L^2 like,d1,d2 =',np.round(e,1),flush=True)
