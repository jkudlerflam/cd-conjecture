import sys
from ladder_eff import *
q=int(sys.argv[1]); L=int(sys.argv[2]); N=int(sys.argv[3]); tau=float(sys.argv[4])
conts=sys.argv[5].split(';')
m=LD.parameters(q)['m']; ls=leg(L,q,N)
for cs in conts:
    c=tuple(int(x) for x in cs.split(','))
    out={}
    for f in (0,1,-1):
        B,H=ladder_H(L,q,c,tau,legstates=ls,fermion=f)
        out[f]=round(float(lowest(H,1)[0]),4)
    print(cs,'boson',out[0],'fermion pbc',out[1],'apbc',out[-1],flush=True)
