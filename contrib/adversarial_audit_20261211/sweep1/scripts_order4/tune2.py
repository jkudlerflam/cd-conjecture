"""Q5 nonlinear: minimise ||S1||,||S2 rows on P2||,||K3||,||K4 on P2|| over a reduced real jet set
(the parameters spanning the admissible tangent found by lin.py + p2 + s4). Report best residual,
V3, V4, S2 gap on P\\P2. L=10."""
import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
from scipy.optimize import least_squares
L=10; q=int(sys.argv[1])
W2=np.array([w for w in range(1<<L) if (lambda s: len(s)<2 or all(((s[(i+1)%len(s)]-s[i])%L)>=3 for i in range(len(s))))([j for j in range(L) if w>>j&1])])
names=[(1,'u'),(1,'t'),(2,'v'),(2,'u'),(2,'t'),(2,'p'),(3,'a'),(3,'b'),(3,'u'),(3,'t'),(4,'u'),(4,'t'),(4,'s')]
def build(x):
    extra={}
    for xi,(o,k) in zip(x,names): extra.setdefault(o,{}); extra[o][k]=xi
    return jets(q,extra)
def full(x):
    P,S=hierarchy(L,build(x)); pos={w:i for i,w in enumerate(P)}
    idx=np.array([pos[w] for w in W2]); rest=np.setdiff1d(np.arange(len(P)),idx)
    S2r=S[2][np.ix_(rest,rest)]; gap=np.linalg.eigvalsh((S2r+S2r.conj().T)/2).min()
    perm=np.concatenate([idx,rest]); T=[t[np.ix_(perm,perm)] for t in S[2:]]
    K=series_schur(T,np.arange(len(idx))) if gap>1e-6 else None
    return S,idx,gap,K
def resid(x):
    S,idx,gap,K=full(x)
    if K is None: return np.full(5000,10.)
    v=np.concatenate([S[1].ravel(),S[2][idx].ravel(),K[1].ravel(),K[2].ravel()])
    v=np.concatenate([np.abs(v)]); return np.pad(v,(0,max(0,5000-len(v))))[:5000] if False else v
def report(x):
    S,idx,gap,K=full(x)
    if K is None: return dict(S2gap=gap,fail='P2 constraint lost')
    d=np.diag(K[2]).real; V={}
    for i,w in enumerate(W2):
        if bin(w).count('1')==2 and w&1:
            j=[k for k in range(1,L) if w>>k&1][0]; V[min(j,L-j)]=round(d[i],5)
    return dict(S1=np.abs(S[1]).max(),S2P2=np.abs(S[2][idx]).max(),S2gap=round(gap,4),K3=np.abs(K[1]).max(),K4=np.abs(K[2]).max(),V=V)
x0=np.zeros(len(names)); print('default',report(x0),flush=True)
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 0)
best=None
for trial in range(int(sys.argv[3]) if len(sys.argv)>3 else 3):
    xs=x0 if trial==0 else rng.normal(scale=0.7,size=len(names))
    sol=least_squares(resid,xs,diff_step=1e-6,max_nfev=int(sys.argv[4]) if len(sys.argv)>4 else 60)
    print('trial',trial,'cost',round(sol.cost,6),report(sol.x),flush=True)
    print('   x:',{f'{o}{k}':round(v,4) for (o,k),v in zip(names,sol.x) if abs(v)>1e-4},flush=True)
