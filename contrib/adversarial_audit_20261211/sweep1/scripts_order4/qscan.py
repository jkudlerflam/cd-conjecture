"""K4 on P2 vs the branch parameter q (p2=q, with the default q-polynomial counterterms u4,t4,s4), L=10.
Report V(gap) for gaps 3,4,5 and max |K4 - pair-additive| and offdiag."""
import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
L=11
W2=[w for w in range(1<<L) if (lambda s: len(s)<2 or all(((s[(i+1)%len(s)]-s[i])%L)>=3 for i in range(len(s))))([j for j in range(L) if w>>j&1])]
for q in [0.5,1,1.5,2,2.5,3,3.5,4,5]:
    P,S=hierarchy(L,jets(q)); pos={w:i for i,w in enumerate(P)}
    idx=np.array([pos[w] for w in W2]); rest=np.setdiff1d(np.arange(len(P)),idx)
    ok=np.abs(S[2][idx]).max()
    perm=np.concatenate([idx,rest]); T=[t[np.ix_(perm,perm)] for t in S[2:]]
    K=series_schur(T,np.arange(len(idx)))[2]
    d=np.diag(K).real; V={}
    for i,w in enumerate(W2):
        if bin(w).count('1')==2 and w&1:
            j=[k for k in range(1,L) if w>>k&1][0]; V[min(j,L-j)]=round(d[i],5)
    one=[d[i] for i,w in enumerate(W2) if bin(w).count('1')==1]
    print(f"q={q}: S2rows(P2)={ok:.1e} vac={d[0]:.4f} 1body={max(map(abs,one)):.2e} V={V} offdiag={np.abs(K-np.diag(np.diag(K))).max():.2e}",flush=True)
