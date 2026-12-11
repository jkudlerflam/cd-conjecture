# Counterexample to "O1 holds if exchange amplitudes <= 0 in a label-blind gauge":
# d=4 NN ring, site states {0,A,B,C}, hard-core labelled objects, NN hops, labels ride along.
# All hops -t except bond (1,2) with +t (label-blind, non-exchange move). The only label-permuting
# move (wrap L-1 <-> 0, cyclic relabelling of canonical order) has amplitude -t <= 0.
import numpy as np, itertools, sys
def run(L,content,tpos=1.0,flipbond=1,J=0.0):
    labels=[];
    for l,cnt in enumerate(content): labels+= [l+1]*cnt
    N=len(labels)
    states=set()
    for pos in itertools.combinations(range(L),N):
        for perm in set(itertools.permutations(labels)):
            s=[0]*L
            for p,a in zip(pos,perm): s[p]=a
            states.add(tuple(s))
    states=sorted(states); idx={s:i for i,s in enumerate(states)}
    H=np.zeros((len(states),)*2)
    for s in states:
        i=idx[s]
        for b in range(L):
            x,y=b,(b+1)%L
            if (s[x]==0)!=(s[y]==0):
                t=list(s); t[x],t[y]=t[y],t[x]
                amp=+tpos if b==flipbond else -1.0
                H[idx[tuple(t)],i]+=amp
            elif s[x] and s[y] and J:   # in-place swap, amplitude -J (<=0)
                t=list(s); t[x],t[y]=t[y],t[x]
                if tuple(t)!=s: H[idx[tuple(t)],i]+=-J
                else: H[i,i]+=-J
    return np.linalg.eigvalsh(H)[0]
L=int(sys.argv[1]) if len(sys.argv)>1 else 7
for J in [0.0,0.5]:
  for cont in [(2,0),(1,1)]:
    print('L',L,'J',J,cont,round(run(L,cont,J=J),6))
  for cont in [(3,0,0),(2,1,0),(1,1,1)]:
    print('L',L,'J',J,cont,round(run(L,cont,J=J),6))
  print('control all -t:',[round(run(L,c,tpos=-1.0,J=J),6) for c in [(3,0,0),(2,1,0),(1,1,1)]])
