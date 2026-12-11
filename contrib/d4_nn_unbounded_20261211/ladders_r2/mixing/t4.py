from effmodel_contacts import *
t=128/3
for L in [72,144]:
  legs=legdata(L,3,2)
  for W in [10]:
    for V in [-4,-4.2,-4.4,-4.5,-4.6,-4.7,-4.8]:
        p=dict(tau=t,W=W*t,Vp=V*t,Vm=V*t)
        e={c:(lowest(build(L,3,c,p,legs)[1],1)[0]+2*t)/t for c in [(2,0,0),(1,1,0)]}
        print(L,W,V,{c:round(v*L*L,3) for c,v in e.items()},flush=True)
