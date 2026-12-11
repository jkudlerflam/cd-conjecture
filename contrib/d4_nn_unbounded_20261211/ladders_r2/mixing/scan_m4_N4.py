"""m=4: N=4, L=32 sector energies over tau, X, V (W=10). Is any mixed sector lowest without binding (all E>0)?"""
import itertools
from effmodel_contacts import *
L=32; N=4; legs=legdata(L,1,N); conts=list(cyclic_reps(N,4))
for tau,X,V in itertools.product([0.3,1,3],[-2,0,2],[0,-1,-2,-3,-4]):
    p=dict(tau=tau,W=10,Vp=V,Vm=V,X=X)
    e={c:lowest(build(L,1,c,p,legs)[1])[0]+N*tau for c in conts}
    s=sorted(e.items(),key=lambda kv:kv[1])
    flag='MIXED-UNBOUND' if s[0][0]!=(0,0,0,4) and s[0][1]>0 else ''
    print(tau,X,V,' '.join(f'{"".join(map(str,c))}:{v:+.3f}' for c,v in s[:6]),flag,flush=True)
