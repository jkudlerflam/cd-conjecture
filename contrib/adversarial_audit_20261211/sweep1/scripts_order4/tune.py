"""Q5: can NN jets (orders 1-4) make K4 == 0 on P2 (=> P4 = P2) keeping S1=0, ker S2 = P2(gaps>=3), K3=0?
L=10 (order-4 range < L). Least squares over real jet perturbations."""
import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
from scipy.optimize import least_squares
L=int(sys.argv[2]) if len(sys.argv)>2 else 10; q=int(sys.argv[1])
def P2words(L):
    out=[]
    for w in range(1<<L):
        s=[j for j in range(L) if w>>j&1]
        if len(s)<2 or all(((s[(i+1)%len(s)]-s[i])%L)>=3 for i in range(len(s))): out.append(w)
    return np.array(out)
W2=P2words(L)
keys=[('v',0),('u',0),('t',0),('t',1),('p',0),('p',1),('f',0),('f',1),('a',0),('a',1),('b',0),('b',1)]
orders=[int(x) for x in (sys.argv[3] if len(sys.argv)>3 else '1234')]
names=[(o,k,c) for o in orders for (k,c) in keys]+[(4,'s',0)]
def build(x):
    extra={}
    for xi,(o,k,c) in zip(x,names):
        extra.setdefault(o,{}); extra[o][k]=extra[o].get(k,0)+(xi if c==0 else 1j*xi)
    return jets(q,extra)
def resid(x,report=False):
    P,S=hierarchy(L,build(x))
    pos={w:i for i,w in enumerate(P)}
    idx=np.array([pos[w] for w in W2])
    rest=np.setdiff1d(np.arange(len(P)),idx)
    r=[S[1].ravel(), S[2][idx].ravel()]          # order-1 zero; S2 rows on P2 zero (P2 in kernel)
    S2r=S[2][np.ix_(rest,rest)]; mineig=np.linalg.eigvalsh((S2r+S2r.conj().T)/2).min()
    # K on P2 (P2 = occupation set W2 assumed; valid when its rows vanish)
    T=[s for s in S[2:]]
    perm=np.concatenate([idx,rest]); T=[t[np.ix_(perm,perm)] for t in T]
    if mineig<1e-6:
        return np.concatenate([np.abs(a) for a in r]+[np.full(len(W2)**2*2,10.)]) if not report else (r,mineig)
    K=series_schur(T,np.arange(len(idx)))
    r+= [K[1].ravel(), K[2].ravel()]
    v=np.concatenate(r); v=np.concatenate([v.real,v.imag])
    if report: return dict(S1=np.abs(r[0]).max(),S2onP2=np.abs(r[1]).max(),S2gap=mineig,K3=np.abs(r[2]).max(),K4=np.abs(r[3]).max(),K4diag=np.round(np.diag(K[2]).real,4))
    return v
x0=np.zeros(len(names))
print('default:',resid(x0,True)['K4'],flush=True)
best=None
rng=np.random.default_rng(0)
for trial in range(int(sys.argv[4]) if len(sys.argv)>4 else 4):
    xs=x0 if trial==0 else rng.normal(scale=0.5,size=len(names))
    sol=least_squares(resid,xs,diff_step=1e-6,max_nfev=400)
    rep=resid(sol.x,True)
    print('trial',trial,'cost',sol.cost,{k:v for k,v in rep.items() if k!='K4diag'},flush=True)
    if best is None or sol.cost<best.cost: best=sol
np.save(f'/tmp/audit/order4/tune_best_q{q}_L{L}.npy',best.x)
print('best x nonzero:',[(names[i],round(best.x[i],5)) for i in range(len(names)) if abs(best.x[i])>1e-4])
