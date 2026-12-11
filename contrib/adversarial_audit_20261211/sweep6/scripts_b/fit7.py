"""Locality of gadget-induced changes: fit with range-R TI pattern operators (P4 compression); add order-6 ct; order 7, 8."""
import sys, numpy as np, json
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *
name=sys.argv[1]; L=int(sys.argv[2]); R=int(sys.argv[3]); N=int(sys.argv[4]) if len(sys.argv)>4 else 7
q,js=G[name]; m=4 if q==1 else 3
H0=Hdefault(L,q,N); a=nested(H0); P4=a['P4']
H=[h.copy() for h in H0]
for (k,amp,lo,hi,i,o) in js: H[k]=(H[k]+pat(L,amp,lo,hi,i,o)).tocsr()
pats=[p for p in range(1<<R) if not (p&(p>>1))]
def opsR(R):
    pats=[p for p in range(1<<R) if not (p&(p>>1))]; ops=[]
    for u in pats:
        for v in pats:
            if u>v: continue
            uo=[j for j in range(R) if u>>j&1]; vo=[j for j in range(R) if v>>j&1]
            ops.append(pat(L,1.0,0,R-1,vo,uo,herm=True)*(0.5 if u==v else 1))
            if u!=v: ops.append(pat(L,1j,0,R-1,vo,uo,herm=True))
    return ops
ops=opsR(R); comp=[o[P4][:,P4].toarray() for o in ops]
A=np.array([c.ravel() for c in comp]).T; Ar=np.vstack([A.real,A.imag])
def fit(T):
    c,*_=np.linalg.lstsq(Ar,np.concatenate([T.ravel().real,T.ravel().imag]),rcond=None)
    res=T-sum(cc*cp for cc,cp in zip(c,comp)); return c,res
def opsum(c): return sum(cc*o for cc,o in zip(c,ops) if abs(cc)>1e-13)
b=nested(H)
for k in range(2,len(b['F'])):
    D=b['F'][k]-a['F'][k]; c,res=fit(D)
    print('no ct: order',k+4,'change max %.3f; residual after range-%d fit %.2e classes'%(abs(D).max(),R,abs(res).max()),classify(P4,res,L,m,1e-8))
# exchange X: span-8 q3 / span-9 q1 bare exchange from h6 change, then ct6 = -fit(offdiag(D6-X))
D6=b['F'][2]-a['F'][2]
if q==3: ex=[(-1,6,[0,5],[-1,6])]
else: ex=[(-3,5,[0,5],[-3,4])]
X=0
for lo,hi,i,o in ex:
    amp=D6[list(P4).index(sum(1<<((j)%L) for j in o)),list(P4).index(sum(1<<(j%L) for j in i))]
    print('exchange',i,'->',o,'amp',np.round(amp,6)); X=X+pat(L,amp,lo,hi,i,o)
Xc=X[P4][:,P4].toarray()
T=D6-Xc; T=T-np.diag(np.diag(T)); c,res=fit(T); res=res-np.diag(np.diag(res))
print('order-6 offdiag(D6-X) residual after range-%d fit %.2e'%(R,abs(res).max()))
ct=opsum(c); ct=ct-sparse.diags(ct.diagonal())  # off-diagonal part only, range R by construction
H[6]=(H[6]-ct).tocsr()
b=nested(H)
for k in range(2,len(b['F'])):
    D=b['F'][k]-a['F'][k]
    if k==2: D=D-Xc; D=D-np.diag(np.diag(D))
    c2,res=fit(D)
    print('with ct6: order',k+4,'(offdiag minus X at 6)' if k==2 else '','classes',classify(P4,D,L,m,1e-8),' range-%d fit residual %.2e'%(R,abs(res).max()))
ix={int(s):i for i,s in enumerate(P4)}
D7=b['F'][3]-a['F'][3]
print('with ct6: order-7 N=1 hops',{r:np.round(D7[ix[1<<r],ix[1]].real,4) for r in range(1,L) if abs(D7[ix[1<<r],ix[1]])>1e-9})
print('ct6 nnz ops',int((abs(c)>1e-12).sum()),'max coef %.3f'%abs(c).max())

D7=b['F'][3]-a['F'][3]; c7,res7=fit(D7)
big=np.argwhere(abs(res7)>0.3)
seen=0
for i,j in big:
    if seen>12: break
    if label_class(int(P4[i]),int(P4[j]),L,m)=='diag': continue
    print('  resid7',occ(int(P4[j]),L),'->',occ(int(P4[i]),L),'D7 %.3f resid %.3f'%(D7[i,j].real,res7[i,j].real),label_class(int(P4[i]),int(P4[j]),L,m)); seen+=1
