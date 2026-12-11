from effmodel_contacts import *
L=64; legs=legdata(L,1,2)
for tau in [1,3]:
  for lam in [0,2,4,20]:
    for W in [0,20]:
        p=dict(tau=tau,W=W,lam=lam)
        e={c:lowest(build(L,1,c,p,legs)[1],2)+2*tau for c in [(2,0,0,0),(1,1,0,0),(1,0,1,0)]}
        print(L,tau,lam,W,{c:np.round(v,4) for c,v in e.items()},flush=True)
