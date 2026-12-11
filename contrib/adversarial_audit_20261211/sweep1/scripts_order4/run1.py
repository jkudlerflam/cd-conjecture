import sys; sys.path.insert(0,'/tmp/audit/order4')
from eff4 import *
import numpy as np
for L in [int(x) for x in sys.argv[1:]]:
  for q in (1,3):
    P,S=hierarchy(L,jets(q))
    r=stage2(P,S)
    ker=r['ker']
    # is null space spanned by occupation states?
    wt=(abs(ker)**2).sum(1); occ=np.flatnonzero(wt>1e-8)
    words=P[occ]; ok=np.allclose(wt[occ],1)
    # occupation basis for P2
    E=np.zeros((len(P),len(occ))); E[occ,np.arange(len(occ))]=1
    Rot=E.T@ker  # unitary on P2
    K3=Rot@r['K'][1]@Rot.conj().T; K4=Rot@r['K'][2]@Rot.conj().T
    def gaps(w):
        s=[j for j in range(L) if w>>j&1]; return tuple(sorted(((s[(i+1)%len(s)]-s[i])%L or L) for i in range(len(s)))) if s else ()
    mingap=min((min(gaps(w)) for w in words if bin(w).count('1')>=2),default=None)
    print(f"L={L} q={q} |P|={len(P)} |S1|={r['S1']:.1e} S2herm={r['S2herm']:.1e} S2 min pos eig={r['S2min']:.4f} min eig={r['S2neg']:.2e} |P2|={r['nk']} occ-aligned={ok} min gap in P2={mingap}")
    print(f"   |K3 on P2|={np.abs(K3).max():.2e}  K4 herm err={np.abs(K4-K4.conj().T).max():.1e}  K4 offdiag max={np.abs(K4-np.diag(np.diag(K4))).max():.2e}")
    d=np.diag(K4).real
    # model: sum over pairs of V(gap), test two-body additivity with pair distances (ring distance min(d,L-d)) 
    Ns=np.array([bin(w).count('1') for w in words])
    print("   N=0:",d[Ns==0].round(6)," N=1 max|d|:",abs(d[Ns==1]).max().round(8))
    V={}
    for i,w in enumerate(words):
        if Ns[i]==2:
            s=[j for j in range(L) if w>>j&1]; dd=(s[1]-s[0]); dd=min(dd,L-dd); V.setdefault(dd,set()).add(round(d[i],8))
    print("   two-body V(dist):",{k:sorted(v) for k,v in sorted(V.items())})
    # test pairwise additivity over all N>=3 (all pairs, ring distance)
    worst=0;bad=[]
    for i,w in enumerate(words):
        if Ns[i]>=3:
            s=[j for j in range(L) if w>>j&1]
            pred=sum(list(V.get(min((y-x)%L,(x-y)%L),{0.0}))[0] for x,y in itertools.combinations(s,2))
            e=d[i]-pred
            if abs(e)>1e-7: bad.append((w,Ns[i],gaps(w),round(d[i],6),round(pred,6)))
            worst=max(worst,abs(e))
    print("   N>=3 count",(Ns>=3).sum(),"max deviation from pair-additivity",round(worst,8),"nbad",len(bad))
    for b in bad[:8]: print("     ",b)
    vals,cnt=np.unique(np.round(d,6),return_counts=True); print("   diag values:",dict(zip(vals,cnt)))
    np.save(f'/tmp/audit/order4/K4_L{L}_q{q}.npy',K4); np.save(f'/tmp/audit/order4/words_L{L}_q{q}.npy',words)
