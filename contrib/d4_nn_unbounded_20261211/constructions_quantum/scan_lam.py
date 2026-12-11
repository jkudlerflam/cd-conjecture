import sys
from ladder_eff import *
q=int(sys.argv[1]); L=int(sys.argv[2]); N=int(sys.argv[3]); tau=float(sys.argv[4])
lams=[float(x) for x in sys.argv[5].split(',')]
m=LD.parameters(q)['m']; ls=leg(L,q,N)
conts=sys.argv[6].split(';')
for lam in lams:
    out=[]
    for cs in conts:
        c=tuple(int(x) for x in cs.split(','))
        B,H=ladder_H(L,q,c,tau,legstates=ls,lam=lam)
        out.append((cs,round(float(lowest(H,1)[0]),4)))
    print('lam',lam,out,flush=True)
