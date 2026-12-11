import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep4/b')
import k6gen
from k4gen import popc, gaps
from eff4 import series_schur
def nchg(L,J,rule):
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
    best=(0,None)
    for a in st4:
      for b in st4:
        if popc(a)==popc(b)+1 and (a&b)==b:
          d=abs(K6[ix[a],ix[b]]-cre[(a^b).bit_length()-1])
          if d>best[0]: best=(d,(gaps(b,L),gaps(a,L)))
    return abs(cre[0]),best
L=int(sys.argv[1])
r3=lambda g: all(x!=4 for x in g); r1=lambda g: all(x!=3 for x in g)
for name,q,rule in [('q3',3,r3),('q1',1,r1)]:
  for lab,ex2,ex3 in [('a2',dict(a=0.2),{}),('b2',dict(b=0.2),{}),('v2',dict(v=0.3),{}),('t3',{},dict(t=0.2)),('u3',{},dict(u=0.2)),('v3',{},dict(v=0.2)),('p3',{},dict(p=0.2)),('a3',{},dict(a=0.2)),('f3',{},dict(f=0.2)),('Re alpha shift (z)',None,None),('v1',None,None)]:
    J={0:dict(v=1.),1:dict(a=1,b=-1),2:dict(p=q)}
    if lab.startswith('Re'): J[1]=dict(a=1.2,b=-0.8); J[2]['p']=q+0.04  # z=0.2: p-> q+z^2
    elif lab=='v1': J[1]['v']=0.3
    else: J[2].update(ex2); J[3]=dict(ex3)
    c,b=nchg(L,J,rule); print(name,lab,'1-body creation %.3e  two-body N-changing dev %.3e'%(c,b[0]),b[1],flush=True)
