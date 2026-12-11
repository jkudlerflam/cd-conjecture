"""Own recheck of manybody heis_pr8 thresholds: SU(n) swap ring H = sum_i P_{i,i+1} (periodic), all contents."""
import itertools, numpy as np, sys
import scipy.sparse as sp, scipy.sparse.linalg as sla
def E0(counts):
    n=len(counts); N=sum(counts)
    word=[a for a in range(n) for _ in range(counts[a])]
    st=sorted(set(itertools.permutations(word)))
    pos={s:i for i,s in enumerate(st)}
    R=[];C=[];V=[]
    for i,s in enumerate(st):
        for b in range(N):
            j=(b+1)%N; t=list(s); t[b],t[j]=t[j],t[b]
            R.append(pos[tuple(t)]); C.append(i); V.append(1.0)
    H=sp.csr_matrix((V,(R,C)),shape=(len(st),len(st)))
    if len(st)<400: return np.linalg.eigvalsh(H.toarray())[0]
    return sla.eigsh(H,k=1,which='SA',tol=1e-10)[0][0]
n,N=int(sys.argv[1]),int(sys.argv[2])
E={}
for c in itertools.product(range(N+1),repeat=n):
    if sum(c)!=N: continue
    key=tuple(sorted(c,reverse=True))
    if key not in E: E[key]=E0(key)
def allpresent(eps):
    best=None
    for key,e in E.items():
        for p in set(itertools.permutations(key)):
            v=e+np.dot(eps,p)
            if best is None or v<best[0]-1e-12: best=(v,p)
    return min(best[1])>0
for mode in ('lin','one'):
    lo,hi=0.0,8.0
    for _ in range(40):
        D=(lo+hi)/2
        eps=np.arange(n)*D/(n-1) if mode=='lin' else np.array([0]*(n-1)+[D])
        if allpresent(eps): lo=D
        else: hi=D
    print(f'n={n} N={N} Dc_{mode}={lo:.6f}')
