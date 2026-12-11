"""m=3 (q=3): sector ground energies vs inter-leg contacts. Units of t=128/3."""
import sys, itertools, json
from effmodel_contacts import *
t=128/3
L=int(sys.argv[1]); N=int(sys.argv[2])
legs=legdata(L,3,N)
conts=list(cyclic_reps(N,3))
for tau,W,V,X in itertools.product([0.5,1,2],[0,5],[0,-3,-4,-4.5],[0,1,-1]):
    p=dict(tau=tau*t,W=W*t,Vp=V*t,Vm=V*t,X=X*t)
    e={c:(lowest(build(L,3,c,p,legs)[1])[0])/t+N*tau for c in conts}
    best=min(e,key=e.get)
    print(tau,W,V,X,' '.join(f'{"".join(map(str,c))}:{v:+.4f}' for c,v in sorted(e.items(),key=lambda kv:kv[1])),'BEST',best,flush=True)
