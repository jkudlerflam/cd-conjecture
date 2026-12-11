import sys; sys.path.insert(0,'/home/user/cd-conjecture/contrib/d4_nn_unbounded_20261211/ladders_r2/mixing')
from effmodel_contacts import *
t=128/3; L=int(sys.argv[1])
for V in [0,-3,-4]:
  p=dict(tau=0.5*t,W=0,Vp=V*t,Vm=V*t,X=0)
  out={}
  for N in (1,2,3):
    legs=legdata(L,3,N)
    for c in cyclic_reps(N,3):
      out[c]=lowest(build(L,3,c,p,legs)[1])[0]/t+N*0.5
  e1=out[(0,0,1)] if (0,0,1) in out else min(v for c,v in out.items() if sum(c)==1)
  print(L,'V',V,{''.join(map(str,c)):round(v,4) for c,v in out.items()},'E1',round(e1,4))
