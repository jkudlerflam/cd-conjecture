"""Independent check of nogo A2.2 species histogram over acyclic-U face classes (0:101,1:324,2:149,3:140,4:13,5:7,6:3,7:1)."""
import itertools, numpy as np, collections
from scipy.sparse.csgraph import connected_components
R=range(4); E=[(a,b) for a in R for b in R]
def A_of(m):
    A=np.zeros((4,4),int)
    for k,(a,b) in enumerate(E):
        if m>>k&1:A[a,b]=1
    return A
def ok(m):
    A=A_of(m); n,l=connected_components(A,directed=True,connection='strong')
    return all(l[a]==l[b] for a,b in zip(*np.nonzero(A)))
good=[m for m in range(1,1<<16) if ok(m)]
def canon(m):
    best=None
    for p in itertools.permutations(R):
        r=0
        for k,(a,b) in enumerate(E):
            if m>>k&1: r|=1<<(p[a]*4+p[b])
        best=r if best is None or r<best else best
    return best
reps=sorted({canon(m) for m in good})
hist=collections.Counter(); nacyc=0; seven=[]
for m in reps:
    A=A_of(m); Lam=[a for a in R if A[a,a]]; U=[a for a in R if not A[a,a]]
    AU=A[np.ix_(U,U)]
    if np.trace(np.linalg.matrix_power(AU+np.eye(len(U),dtype=int)*0,1))!=0 and False: pass
    # acyclic test: nilpotent
    if len(U) and np.any(np.linalg.matrix_power(AU,len(U))): continue
    nacyc+=1; cnt=0
    for k in range(1,len(U)+1):
        for path in itertools.permutations(U,k):
            if all(A[path[i],path[i+1]] for i in range(k-1)) and any(A[l,path[0]] for l in Lam) and any(A[path[-1],l] for l in Lam):
                cnt+=1
    hist[cnt]+=1
    if cnt==7: seven.append(m)
print("acyclic-U classes",nacyc,"hist",dict(sorted(hist.items())))
print("species-7 class edges",[E[k] for k in range(16) if seven[0]>>k&1] if seven else None)
