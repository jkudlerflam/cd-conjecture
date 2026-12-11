"""m=4: E*L^2 of like (2000), Delta=1 (1100), Delta=2 (1010) pairs at L=128 over tau, W (no V/X effect on Delta=2)."""
from effmodel_contacts import *
L=128; legs=legdata(L,1,2)
for tau in [0.1,0.3,1,3,10]:
  for W in [0,1000]:
    p=dict(tau=tau,W=W)
    e={c:(lowest(build(L,1,c,p,legs)[1],1)[0]+2*tau)*L*L for c in [(2,0,0,0),(1,1,0,0),(1,0,1,0)]}
    print('tau',tau,'W',W,' '.join(f'{"".join(map(str,c))}:{v:.1f}' for c,v in e.items()),'| hard-core ref',round(32*np.pi**2,1),flush=True)
