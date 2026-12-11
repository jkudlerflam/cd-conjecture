"""Linear response of the admissibility residuals and of K4 on P2 to every real NN jet parameter (orders 1-4), L=10.
Question: is there a tangent direction keeping S1=0, P2 rows of S2 =0, K3=0, K4 (all entries except gap-g pair diagonals)=0
while moving the gap-g pair value? Plus which parameters generate which K4 structures."""
import sys,os; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
L=10; q=int(sys.argv[1]); g=3 if q==1 else 4
W2=[];
for w in range(1<<L):
    s=[j for j in range(L) if w>>j&1]
    if len(s)<2 or all(((s[(i+1)%len(s)]-s[i])%L)>=3 for i in range(len(s))): W2.append(w)
W2=np.array(W2)
def npairs(w):
    s=[j for j in range(L) if w>>j&1]
    if len(s)==2: d=s[1]-s[0]; return int(min(d,L-d)==g)
    if len(s)<2: return 0
    return sum(1 for i in range(len(s)) if (s[(i+1)%len(s)]-s[i])%L==g)
NP=np.array([npairs(w) for w in W2]); NN=np.array([bin(w).count('1') for w in W2])
keys=[('v',0),('u',0),('t',0),('t',1),('p',0),('p',1),('f',0),('f',1),('a',0),('a',1),('b',0),('b',1)]
names=[(o,k,c) for o in (1,2,3,4) for (k,c) in keys]
def build(x):
    extra={}
    for xi,(o,k,c) in zip(x,names):
        if xi: extra.setdefault(o,{}); extra[o][k]=extra[o].get(k,0)+(xi if c==0 else 1j*xi)
    return jets(q,extra)
def blocks(x):
    P,S=hierarchy(L,build(x)); pos={w:i for i,w in enumerate(P)}
    idx=np.array([pos[w] for w in W2]); rest=np.setdiff1d(np.arange(len(P)),idx)
    perm=np.concatenate([idx,rest]); T=[t[np.ix_(perm,perm)] for t in S[2:]]
    K=series_schur(T,np.arange(len(idx)))
    return S[1], S[2][idx], K[1], K[2]
b0=blocks(np.zeros(len(names)))
h=1e-5; D=[]
for i in range(len(names)):
    x=np.zeros(len(names)); x[i]=h; bp=blocks(x); x[i]=-h; bm=blocks(x)
    D.append([(p-m)/(2*h) for p,m in zip(bp,bm)])
# K4 structure per parameter
K40=b0[3]
print(f"q={q} L={L} |P2|={len(W2)}")
fit_basis=np.diag(NP.astype(float))
rows=[]
for i,nm in enumerate(names):
    dS1,dS2,dK3,dK4=D[i]
    dg=np.diag(dK4).real; off=np.abs(dK4-np.diag(np.diag(dK4))).max()
    # decompose diagonal into const+N+pair-g
    A=np.stack([np.ones(len(W2)),NN,NP],1); c,res,*_=np.linalg.lstsq(A,dg,rcond=None)
    resid=np.abs(A@c-dg).max()
    rows.append((nm,np.abs(dS1).max(),np.abs(dS2).max(),np.abs(dK3).max(),off,c,resid))
    print(f"{str(nm):16s} dS1={np.abs(dS1).max():.2e} dS2[P2]={np.abs(dS2).max():.2e} dK3={np.abs(dK3).max():.2e} dK4off={off:.2e} dK4diag=const {c[0]:+.3f} N {c[1]:+.3f} pair{g} {c[2]:+.4f} other {resid:.1e}")
# tangent analysis: constraints = all of dS1,dS2,dK3, offdiag K4, and diag K4 minus pair-g part (const & N fixable by s4,u4 but keep them in, they are params)
def vec(blk,i):
    dS1,dS2,dK3,dK4=D[i]
    dg=np.diag(dK4); P=dg-NP*0  # full
    off=(dK4-np.diag(dg)).ravel()
    # diagonal part orthogonal to pair-g pattern
    u=NP/np.linalg.norm(NP); dperp=dg-u*(u@dg)
    v=np.concatenate([dS1.ravel(),dS2.ravel(),dK3.ravel(),off,dperp])
    return np.concatenate([v.real,v.imag])
Cmat=np.stack([vec(None,i) for i in range(len(names))],1)
tgt=np.array([ (NP/np.linalg.norm(NP))@np.diag(D[i][3]).real for i in range(len(names))])
U,s,Vt=np.linalg.svd(Cmat,full_matrices=False); rank=(s>1e-6*s[0]).sum(); null=Vt[rank:].T if rank<len(names) else np.zeros((len(names),0)); print("singular values tail",np.round(s[-12:],6))
print("constraint rank",rank,"of",len(names),"params; null dim",null.shape[1])
print("max |d(pair value)| along admissible tangent (unit norm):",np.abs(tgt@null).max() if null.size else None)
if null.size:
    j=np.argmax(np.abs(tgt@null)); dirn=null[:,np.argmax(np.abs(tgt@null))] if False else null@(null.T@tgt); dirn/=np.linalg.norm(dirn)
    print("best direction components:",[(names[i],round(dirn[i],4)) for i in range(len(names)) if abs(dirn[i])>1e-3])
np.save(f'lin_dir_q{q}.npy',dirn if null.size else np.zeros(1))
