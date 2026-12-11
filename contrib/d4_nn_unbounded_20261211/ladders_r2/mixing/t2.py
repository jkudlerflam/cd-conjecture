from effmodel_contacts import *
t=128/3
for L in [36,72]:
  legs=legdata(L,3,2)
  for tau in [1,3]:
    for V in [0,-2,-3,-4,-5,-6]:
      for W in [0,10]:
        p=dict(tau=tau*t,W=W*t,Vp=V*t,Vm=V*t)
        e={c:(lowest(build(L,3,c,p,legs)[1],2)+2*tau*t)/t for c in [(2,0,0),(1,1,0)]}
        print(L,tau,V,W,{c:np.round(v,4) for c,v in e.items()},flush=True)
