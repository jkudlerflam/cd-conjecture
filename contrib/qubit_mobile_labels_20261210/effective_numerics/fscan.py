"""Spectra per (canonical residue composition, T^m momentum) sector with fastmodel.
usage: python fscan.py m den Ls Js lam kap out.json [nlev]
Compositions related by a cyclic residue shift (translation by one site) or by
reflection are degenerate and only one representative is computed."""
import sys, json, time, numpy as np
from multiprocessing import Pool
import fastmodel as fm
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
Js=[float(x) for x in sys.argv[4].split(',')]; lam=float(sys.argv[5]); kap=float(sys.argv[6]); out=sys.argv[7]
nlev=int(sys.argv[8]) if len(sys.argv)>8 else 3
def canon(c):
    cs=[tuple(int(c[(i+s)%m]) for i in range(m)) for s in range(m)]+[tuple(int(c[(-i+s)%m]) for i in range(m)) for s in range(m)]
    return min(cs)
def job(args):
    L,J=args; N=L//den; M=fm.Model(L,m,N,m); res=[]
    for c in sorted(set(canon(c) for c in M.compositions())):
        for kk in range(L//m):
            H,reps,_=M.H(kk,c,J=J,lam=lam,kap=kap)
            if H.shape[0]==0: continue
            e=fm.lowest(H,nlev)
            res.append(dict(L=L,N=N,J=J,comp=c,k=kk,dim=H.shape[0],E=[float(x) for x in e]))
    return res
if __name__=='__main__':
    t0=time.time()
    with Pool(4) as p:
        allres=p.map(job,[(L,J) for L in Ls for J in Js])
    data=[x for r in allres for x in r]
    json.dump(dict(m=m,den=den,lam=lam,kap=kap,R=3*m,data=data),open(out,'w'))
    print('done',time.time()-t0)
