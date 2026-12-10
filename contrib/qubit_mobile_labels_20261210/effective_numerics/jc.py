"""Threshold J_c(L): smallest |J| at which some mixed residue composition drops below the
single-residue (ferro) energy 0.  usage: python jc.py m den Ls lam kap sign out.json
For L>=56 (m=4) only compositions with at most 2 minority particles are scanned."""
import sys, json, numpy as np
from multiprocessing import Pool
import fastmodel as fm
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
lam=float(sys.argv[4]); kap=float(sys.argv[5]); sign=float(sys.argv[6]); out=sys.argv[7]
t=fm.TT[m]
def canon(c):
    cs=[tuple(int(c[(i+s)%m]) for i in range(m)) for s in range(m)]+[tuple(int(c[(-i+s)%m]) for i in range(m)) for s in range(m)]
    return min(cs)
def job(L):
    N=L//den; M=fm.Model(L,m,N,m)
    comps=[c for c in sorted(set(canon(c) for c in M.compositions())) if max(c)<N]
    if L>=56: comps=[c for c in comps if N-max(c)<=2]
    def emin(J):
        best=(np.inf,None,None)
        for c in comps:
            for kk in range(L//m):
                H,_,_=M.H(kk,c,J=J,lam=lam,kap=kap)
                if H.shape[0]==0: continue
                e=fm.lowest(H,1)[0]
                if e<best[0]: best=(e,c,kk)
        return best
    lo,hi=0.0,8.0*t
    e0=emin(0.0)
    if emin(sign*hi)[0]>0: return dict(L=L,N=N,Jc=None)
    for _ in range(22):
        mid=(lo+hi)/2
        if emin(sign*mid)[0]<0: hi=mid
        else: lo=mid
    b=emin(sign*hi)
    return dict(L=L,N=N,Jc=sign*hi/t,unit='t',comp_at_Jc=b[1],k_at_Jc=b[2],mixed_gap_J0=e0[0]/t,mixed_comp_J0=e0[1])
if __name__=='__main__':
    with Pool(4) as p: res=p.map(job,Ls)
    for r in res: print(r)
    json.dump(dict(m=m,den=den,lam=lam,kap=kap,sign=sign,res=res),open(out,'w'),default=str)
