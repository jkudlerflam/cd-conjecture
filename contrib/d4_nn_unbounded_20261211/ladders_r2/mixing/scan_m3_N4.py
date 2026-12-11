"""m=3: look for (tau,V,X) with a mixed N=4 sector lowest and no bound cluster (all E>0). L=36. Units t."""
import itertools
from effmodel_contacts import *
t=128/3; L=36; N=4
legs=legdata(L,3,N)
conts=list(cyclic_reps(N,3))
for tau,X,V in itertools.product([0.3,1,3],[-2,0,2],[-1,-2,-2.5,-3,-3.5,-4]):
    p=dict(tau=tau*t,W=10*t,Vp=V*t,Vm=V*t,X=X*t)
    e={c:lowest(build(L,3,c,p,legs)[1])[0]/t+N*tau for c in conts}
    s=sorted(e.items(),key=lambda kv:kv[1])
    flag='MIXED-UNBOUND' if s[0][0]!=(0,0,4) and s[0][1]>0 else ''
    print(tau,X,V,' '.join(f'{"".join(map(str,c))}:{v:+.3f}' for c,v in s),flag,flush=True)
