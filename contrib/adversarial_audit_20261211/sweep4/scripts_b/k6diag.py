import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
import k6gen
from k4gen import popc, gaps
# monkeypatch: capture K6 by re-running internals
L=int(sys.argv[1]); mode=sys.argv[2]; extra=len(sys.argv)>3
al=1.3+0.2j; be=-0.8+0.1j
if mode=='X3': p=al*al-al*be+be*be; rule=lambda g: all(x!=4 for x in g)
if mode=='X4': p=(al*al+be*be)/2; rule=lambda g: all(x!=3 for x in g)
if mode=='q3': al,be,p=1,-1,3; rule=lambda g: all(x!=4 for x in g)
J={0:dict(v=1.),1:dict(a=al,b=be),2:dict(p=p)}
if extra: J[2].update(v=0.3,a=0.2j,b=-0.1); J[3]=dict(v=.1,u=.2,t=.1j,p=.2,f=.1,a=.15,b=-.1j)
from eff4 import series_schur
for k in (2,3):
    P,S=k6gen.schurP(L,J,k); st=[int(x) for x in P]; k6gen.fit(L,st,S[k],J,k)
P,S,st2,K=k6gen.levels(L,J,4); k6gen.fit(L,st2,K[2],J,4)
P,S,st2,K=k6gen.levels(L,J,6)
keep=np.array([i for i,s in enumerate(st2) if rule(gaps(s,L))]); rest=np.setdiff1d(np.arange(len(st2)),keep); oo=np.concatenate([keep,rest])
M=series_schur([K[j][np.ix_(oo,oo)] for j in (2,3,4)],np.arange(len(keep))); st4=[st2[i] for i in keep]
k6gen.fit(L,st4,M[1],J,5)
P,S,st2,K=k6gen.levels(L,J,6)
M=series_schur([K[j][np.ix_(oo,oo)] for j in (2,3,4)],np.arange(len(keep)))
K6=M[2]; ix={s:i for i,s in enumerate(st4)}
cre={y:K6[ix[1<<y],ix[0]] for y in range(L)}
print('N0->1 creation',np.round(cre[0],5),' N0->2 elems max',max(abs(K6[ix[a],ix[0]]) for a in st4 if popc(a)==2))
rows=[]
for a in st4:
  for b in st4:
    if popc(a)>popc(b):
      v=K6[ix[a],ix[b]]
      ref=cre[(a^b).bit_length()-1] if popc(a)-popc(b)==1 and (a&b)==b else 0
      if abs(v-ref)>1e-9: rows.append((abs(v-ref),popc(b),popc(a),gaps(b,L),gaps(a,L),[j for j in range(L) if b>>j&1],[j for j in range(L) if a>>j&1],np.round(v,4),np.round(ref,4)))
rows.sort(key=lambda r:-r[0])
for r in rows[:12]: print(r)
print('count',len(rows))
