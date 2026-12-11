"""Independent method: full ED of H(eps)=sum_{k<=4} eps^k H_k at small eps, L=9; low eigenvalues/eps^4, Richardson.
Compare with multiset predicted by K4 = V*#(gap-g pairs) on P2 (+ zeros)."""
import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
L=int(sys.argv[1])
for q in (1,3):
    H=Hs(L,jets(q),4); res=[]
    for eps in (4e-3,2e-3):
        M=sum(eps**k*H[k] for k in range(5)).toarray()
        w=np.linalg.eigvalsh(M)/eps**4; res.append(np.sort(w[w<100]))
    ext=2*res[1]-res[0]
    vals,cnt=np.unique(np.round(ext,3),return_counts=True); print('q',q,'ED eig/eps^4 (Richardson):',dict(zip(vals,cnt)))
    V=8/3 if q==1 else 4; g=3 if q==1 else 4; pred=[]
    for w in range(1<<L):
        s=[j for j in range(L) if w>>j&1]
        if len(s)>=2 and not all(((s[(i+1)%len(s)]-s[i])%L)>=3 for i in range(len(s))): continue
        if len(s)==2: d=s[1]-s[0]; pred.append(V*(min(d,L-d)==g))
        elif len(s)<2: pred.append(0)
        else: pred.append(V*sum(1 for i in range(len(s)) if (s[(i+1)%len(s)]-s[i])%L==g))
    vals,cnt=np.unique(np.round(pred,3),return_counts=True); print('     predicted from two-body K4:',dict(zip(vals,cnt)))
