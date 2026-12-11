"""Two-particle like vs unlike energies (relative to the 2-particle threshold -2tau) in the leading ladder model."""
import sys, itertools
from effmodel_contacts import *
q=int(sys.argv[1]); Ls=[int(x) for x in sys.argv[2].split(',')]
m=LD.parameters(q)['m']
conts=[c for c in cyclic_reps(2,m)]
grid=dict(tau=[1,3],W=[0,2,10],V=[0,-1,-2],X=[0,1])
for L in Ls:
    legs=legdata(L,q,2)
    for tau,W,V,X in itertools.product(*grid.values()):
        p=dict(tau=tau,W=W,Vp=V,Vm=V,X=X)
        e={c:lowest(build(L,q,c,p,legs)[1])[0]+2*tau for c in conts}
        print(L,tau,W,V,X,' '.join(f'{c}:{v:+.5f}' for c,v in e.items()),flush=True)
