"""Spectra per (residue composition, T^m momentum) sector.
usage: python scan.py m nu_den Ls Js lam kap out.json   e.g. 4 8 24,32,40 0,1,2,4 1 1 x.json"""
import sys, json, time, numpy as np
from model import *
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
Js=[float(x) for x in sys.argv[4].split(',')]; lam=float(sys.argv[5]); kap=float(sys.argv[6]); out=sys.argv[7]
def canon(c):
    cs=[tuple(c[(i+s)%m] for i in range(m)) for s in range(m)]+[tuple(c[(-i+s)%m] for i in range(m)) for s in range(m)]
    return min(cs)
res=[]
for L in Ls:
    N=L//den; t0=time.time()
    tab=Table(L,m,N,m)
    comps=sorted(set(canon(c) for c in tab.data))
    for J in Js:
        for c in comps:
            for kk in range(L//m):
                sec=Sector(L,m,N,m,kk,compo=c,states=tab)
                if not sec.reps: continue
                e=lowest(hamiltonian(sec,J=J,lam=lam,kap=kap),3)
                res.append(dict(L=L,N=N,J=J,comp=c,k=kk,dim=len(sec.reps),E=[float(x) for x in e]))
        print(L,J,'done',round(time.time()-t0,1),flush=True)
    json.dump(dict(m=m,den=den,lam=lam,kap=kap,R=3*m,data=res),open(out,'w'))
