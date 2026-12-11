"""Full ED check at general (alpha,beta) tuned to X3=0 (gap-3 penalty killed): predict gap-4 penalty |a-b|^4/4."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
from k4gen import schurP, onebody, addj, Hs, popc, gaps
from eff4 import series_schur
L=int(sys.argv[1]); mode=sys.argv[2]
al=1.3+0.2j; be=-0.8+0.1j
p = al*al-al*be+be*be if mode=='X3' else (al*al+be*be)/2
rng=np.random.default_rng(3)
J={0:dict(v=1.),1:dict(a=al,b=be,v=0.2),2:dict(p=p,v=0.3,a=0.2j,b=-0.1),3:dict(v=.1,u=.2,t=.1j,p=.2,f=.1,a=.15,b=-.1j)}
for k in (2,3):
    P,S=schurP(L,J,k); ct,_=onebody(L,P,S[k]); addj(J,k,{kk:(v.real if kk in('s','u') else v) for kk,v in ct.items()})
# order-4 one-body fit from K4
P,S=schurP(L,J,4)
gs=[gaps(int(x),L) for x in P]
P2=np.array([i for i,g in enumerate(gs) if all(gg>=3 for gg in g)]); R=np.setdiff1d(np.arange(len(P)),P2)
order=np.concatenate([P2,R]); K=series_schur([S[k][np.ix_(order,order)] for k in (2,3,4)],np.arange(len(P2)))
K4=K[2]; st=[int(x) for x in P[P2]]; ix={s:i for i,s in enumerate(st)}
e0=K4[ix[0],ix[0]].real; e1=K4[ix[1],ix[1]].real-e0
hops={r:K4[ix[1<<r],ix[1]] for r in range(1,L)}; print('K4 N=1 hops',{r:np.round(h,6) for r,h in hops.items()})
print('K4 create N0->1',np.round(K4[ix[1],ix[0]],8))
addj(J,4,dict(s=-e0/L,u=-e1,t=-hops[1],f=-K4[ix[1],ix[0]]))
H=Hs(L,J,4)
X3=p-(al*al-al*be+be*be); X4=p-(al*al+be*be)/2
print('pred c3',2/3*abs(X3)**2,'c4',abs(X4)**2,' gap2 penalty',abs(al-be)**2/2)
res=[]
for eps in (0.02,0.01):
    M=sum(eps**k*H[k] for k in range(5)).toarray(); w=np.linalg.eigvalsh(M)/eps**4; res.append(np.sort(w)[:len(P2)+30])
ext=(4*res[1]-res[0])/3
print('eps=0.02:',np.round(res[0][:len(P2)+6],3))
print('eps=0.01:',np.round(res[1][:len(P2)+6],3))
print('dim P2',len(P2))
vals,cnt=np.unique(np.round(res[1][:len(P2)+10],1),return_counts=True); print(dict(zip(vals,cnt)))
