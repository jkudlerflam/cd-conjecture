from effmodel_contacts import *
for L in [32,64]:
  legs=legdata(L,1,2)
  for tau in [1,3]:
    for V in [-2,-4,-6,-8,-12]:
      for X in [0,2]:
        p=dict(tau=tau,W=10,Vp=V,Vm=V,X=X)
        e={c:lowest(build(L,1,c,p,legs)[1],2)+2*tau for c in [(2,0,0,0),(1,1,0,0)]}
        print(L,tau,V,X,{c:np.round(v,4) for c,v in e.items()},flush=True)
