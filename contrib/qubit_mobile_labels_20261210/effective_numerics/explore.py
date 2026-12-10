import sys, itertools, numpy as np, time
from model import *
m=int(sys.argv[1]); L=int(sys.argv[2]); N=int(sys.argv[3]); lam=float(sys.argv[4])
Js=[float(x) for x in sys.argv[5].split(',')]
sts=all_states(L,m,N)
comps=sorted(set(comp(s,L,m) for s in sts))
# reduce by cyclic residue shift and reflection
def canon(c):
    cs=[tuple(c[(i+s)%m] for i in range(m)) for s in range(m)]
    cs+= [tuple(c[(-i+s)%m] for i in range(m)) for s in range(m)]
    return min(cs)
comps=sorted(set(canon(c) for c in comps))
print(len(sts),comps)
for J in Js:
    row=[]
    for c in comps:
        best=[]
        for kk in range(L//m):
            sec=Sector(L,m,N,m,kk,compo=c,states=sts)
            if not sec.reps: continue
            e=lowest(hamiltonian(sec,J=J,lam=lam),2)
            best+= [(x,kk) for x in e]
        best.sort()
        row.append((c,round(best[0][0],4),best[0][1]))
    print('J',J,row,flush=True)
