# Two-leg ladder, hard-core labelled objects, open ends. Leg hops -t (these include every label-permuting
# move in the canonical (x, leg) order); rung hops -t*(-1)^x  => pi flux per plaquette, label-blind,
# all exchange moves <= 0 in this label-blind gauge. Compare content sectors.
import numpy as np, itertools, sys, scipy.sparse as sp, scipy.sparse.linalg as sla
def run(Lx,content,flux=True,tr=1.0):
    labels=[]
    for l,c in enumerate(content): labels+=[l+1]*c
    N=len(labels); sites=[(x,l) for x in range(Lx) for l in range(2)]
    states=[]
    for pos in itertools.combinations(range(2*Lx),N):
        for perm in set(itertools.permutations(labels)):
            s=[0]*(2*Lx)
            for p,a in zip(pos,perm): s[p]=a
            states.append(tuple(s))
    idx={s:i for i,s in enumerate(states)}
    r,c,v=[],[],[]
    bonds=[]
    for x in range(Lx):
        bonds.append((2*x,2*x+1,-tr*((-1)**x if flux else 1)))
        if x<Lx-1:
            bonds.append((2*x,2*x+2,-1.0)); bonds.append((2*x+1,2*x+3,-1.0))
    for s in states:
        i=idx[s]
        for a,b,amp in bonds:
            if (s[a]==0)!=(s[b]==0):
                t=list(s); t[a],t[b]=t[b],t[a]
                r.append(idx[tuple(t)]); c.append(i); v.append(amp)
    H=sp.csr_matrix((v,(r,c)),shape=(len(states),)*2)
    return sla.eigsh(H,k=1,which='SA')[0][0]
for Lx in [4,5,6]:
    for cont in [(3,0,0),(2,1,0),(1,1,1)]:
        print(Lx,cont,'flux',round(run(Lx,cont),6),'noflux',round(run(Lx,cont,flux=False),6))
