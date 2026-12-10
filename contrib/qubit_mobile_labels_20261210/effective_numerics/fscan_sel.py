"""Like fscan.py but only for compositions within distance `dmax` (sum |N_a - N/m|, canonical) of balanced.
usage: python fscan_sel.py m den Ls Js lam kap dmax out.json"""
import sys, json, time, numpy as np
from multiprocessing import Pool
import fastmodel as fm
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
Js=[float(x) for x in sys.argv[4].split(',')]; lam=float(sys.argv[5]); kap=float(sys.argv[6]); dmax=float(sys.argv[7]); out=sys.argv[8]
def canon(c):
    cs=[tuple(int(c[(i+s)%m]) for i in range(m)) for s in range(m)]+[tuple(int(c[(-i+s)%m]) for i in range(m)) for s in range(m)]
    return min(cs)
def job(args):
    L,J,c=args; N=L//den; M=MS[L]; res=[]
    for kk in range(L//m):
        H,_,_=M.H(kk,c,J=J,lam=lam,kap=kap)
        if H.shape[0]==0: continue
        e=fm.lowest(H,3)
        res.append(dict(L=L,N=N,J=J,comp=c,k=kk,dim=H.shape[0],E=[float(x) for x in e]))
    return res
MS={}
if __name__=='__main__':
    t0=time.time(); tasks=[]
    for L in Ls:
        N=L//den; MS[L]=fm.Model(L,m,N,m)
        cs=sorted(set(canon(c) for c in MS[L].compositions()))
        cs=[c for c in cs if sum(abs(x-N/m) for x in c)<=dmax]
        tasks+=[(L,J,c) for J in Js for c in cs]
    with Pool(4) as p: allres=p.map(job,tasks)
    data=[x for r in allres for x in r]
    json.dump(dict(m=m,den=den,lam=lam,kap=kap,R=3*m,data=data),open(out,'w'))
    print('done',time.time()-t0)
