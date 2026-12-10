"""One-body detuning tau*T1 (+h.c.) on H_m at fixed N, full translation momentum K=2pi j/L.
Records lowest levels per K and the residue purity P=sum_a<N_a^2>/N^2 of the overall ground state
(P=1: single residue, P=1/m: balanced).  usage: python tauscan.py m den Ls taus phase out.json"""
import sys, json, numpy as np
from multiprocessing import Pool
import fastmodel as fm
m=int(sys.argv[1]); den=int(sys.argv[2]); Ls=[int(x) for x in sys.argv[3].split(',')]
taus=[float(x) for x in sys.argv[4].split(',')]; phase=float(sys.argv[5]); out=sys.argv[6]
t=fm.TT[m]
def job(args):
    L,g=args; N=L//den; M=fm.Model(L,m,N,1); tau=g*t*np.exp(1j*phase)
    levels=[]; best=(np.inf,None,None)
    for kk in range(L):
        H,reps,per=M.H(kk,None,tau=tau)
        if H.shape[0]==0: continue
        e,v=fm.lowest(H,3,vecs=True)
        levels.append(dict(K=kk,E=[float(x) for x in e]))
        if e[0]<best[0]-1e-12:
            comp=M.comp[np.searchsorted(M.reps,reps)]
            P=float((np.abs(v[:,0])**2*(comp**2).sum(1)).sum()/N**2)
            best=(float(e[0]),kk,P)
    return dict(L=L,N=N,gamma=g,phase=phase,E0=best[0],K0=best[1],purity=best[2],levels=levels)
if __name__=='__main__':
    with Pool(4) as p: R=p.map(job,[(L,g) for L in Ls for g in taus])
    json.dump(dict(m=m,den=den,data=R),open(out,'w'))
    for r in R:
        lv=sorted((e,x['K']) for x in r['levels'] for e in x['E'])
        print(r['L'],r['N'],r['gamma'],'E0=%.4f K0=%d P=%.3f'%(r['E0'],r['K0'],r['purity']),' gaps:',' '.join('%.4f(K%d)'%(e-lv[0][0],k) for e,k in lv[1:6]))
