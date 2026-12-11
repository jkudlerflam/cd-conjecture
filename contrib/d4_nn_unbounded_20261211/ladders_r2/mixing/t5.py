from effmodel_contacts import *
L=128; legs=legdata(L,1,2)
for tau in [0.1,0.3,1,3,10]:
  for W in [0,1000]:
    p=dict(tau=tau,W=W)
    e={c:(lowest(build(L,1,c,p,legs)[1],1)[0]+2*tau)*L*L for c in [(2,0,0,0),(1,1,0,0),(1,0,1,0)]}
    print(tau,W,{c:round(v,2) for c,v in e.items()},'hardcore ref',round(32*np.pi**2,2),flush=True)
