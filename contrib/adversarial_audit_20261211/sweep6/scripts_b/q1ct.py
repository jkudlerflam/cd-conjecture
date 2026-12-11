"""q=1 light clean R6: own counterterm pipeline (orders 3,4,5 on P2/P2/P4; order 6 offdiag), then order 7 classes + locality."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *
L=int(sys.argv[1]); R=6; N=7; q,js=G['q1']; m=4
H0=Hdefault(L,q,N); a=nested(H0); P2=a['P2']; P4=a['P4']; K4def=a['K'][2]
H=[h.copy() for h in H0]
for (k,amp,lo,hi,i,o) in js: H[k]=(H[k]+pat(L,amp,lo,hi,i,o)).tocsr()
pats=[p for p in range(1<<R) if not (p&(p>>1))]; ops=[]
for u in pats:
    for v in pats:
        if u>v: continue
        uo=[j for j in range(R) if u>>j&1]; vo=[j for j in range(R) if v>>j&1]
        ops.append(pat(L,1.0,0,R-1,vo,uo)*(0.5 if u==v else 1))
        if u!=v: ops.append(pat(L,1j,0,R-1,vo,uo))
def fitter(W):
    comp=[o[W][:,W].toarray() for o in ops]; A=np.array([c.ravel() for c in comp]).T; Ar=np.vstack([A.real,A.imag])
    def f(T):
        c,*_=np.linalg.lstsq(Ar,np.concatenate([T.ravel().real,T.ravel().imag]),rcond=None)
        return c,T-sum(cc*cp for cc,cp in zip(c,comp))
    return f
fP2=fitter(P2); fP4=fitter(P4)
opsum=lambda c: sum(cc*o for cc,o in zip(c,ops) if abs(cc)>1e-13)
def stage2(H):
    d0=np.asarray(H[0].diagonal()).real; keep=np.flatnonzero(abs(d0)<1e-9)
    S=schur_series(H,keep); k2=np.flatnonzero(abs(S[2]).max(axis=1)<1e-9); assert np.array_equal(np.arange(1<<L)[keep][k2],P2)
    return S,schur_series(S[2:],k2)
S,K=stage2(H); c,res=fP2(K[1]); print('order3 viol %.3f resid %.1e'%(abs(K[1]).max(),abs(res).max())); H[3]=(H[3]-opsum(c)).tocsr()
S,K=stage2(H); T=K[2]-K4def; c,res=fP2(T); print('order4 viol %.3f resid %.1e'%(abs(T).max(),abs(res).max())); H[4]=(H[4]-opsum(c)).tocsr()
b=nested(H); assert np.array_equal(b['P4'],P4); c,res=fP4(b['F'][1]); print('order5 viol %.3f resid %.1e'%(abs(b['F'][1]).max(),abs(res).max())); H[5]=(H[5]-opsum(c)).tocsr()
b=nested(H); print('check K3 %.1e K4chg %.1e F5 %.1e'%(b['K3'],abs(b['K'][2]-K4def).max(),abs(b['F'][1]).max()))
D6=b['F'][2]-a['F'][2]; print('order6 classes',classify(P4,D6,L,m))
ix={int(s):i for i,s in enumerate(P4)}
def st(l): return sum(1<<(j%L) for j in l)
amp=D6[ix[st([-3,4])],ix[st([0,5])]]; print('exchange {0,5}->{-3,4} amp',amp)
X=pat(L,amp,-3,5,[0,5],[-3,4]); Xc=X[P4][:,P4].toarray()
T=D6-Xc; T=T-np.diag(np.diag(T)); c,res=fP4(T); res=res-np.diag(np.diag(res)); print('order6 offdiag(D6-X) range-6 resid %.2e'%abs(res).max())
ct=opsum(c); ct=ct-sparse.diags(ct.diagonal()); H[6]=(H[6]-ct).tocsr()
b=nested(H); D7=b['F'][3]-a['F'][3]
print('order7 classes',classify(P4,D7,L,m))
print('order7 N=1 hops',{r:np.round(D7[ix[1<<r],ix[1]].real,4) for r in range(1,L) if abs(D7[ix[1<<r],ix[1]])>1e-9})
c,res=fP4(D7); print('order7 range-6 fit resid %.3f'%abs(res).max(),classify(P4,res,L,m,1e-8))
