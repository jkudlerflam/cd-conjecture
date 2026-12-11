import numpy as np, itertools, sys
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh
def runs(s):
    out=[];i=0
    while i<len(s):
        if s[i]=='1':
            j=i
            while j<len(s) and s[j]=='1': j+=1
            out.append(j-i); i=j
        else: i+=1
    return out
def content(s):
    r=runs(s)
    if any(x>3 for x in r): return None
    a=sum(1 for x in r if x in(1,3)); b=sum(1 for x in r if x in(2,3)); return (a,b)
def build(L,nA,nB,t=1,tD=1,U=1,sgn=-1,ring=False):
    w=nA+2*nB
    states=[]
    for pos in itertools.combinations(range(L),w):
        s=['0']*L
        for p in pos: s[p]='1'
        s=''.join(s)
        if content(s)==(nA,nB): states.append(s)
    idx={s:i for i,s in enumerate(states)}
    terms=[('0100','0010',-t),('01100','00110',-t),('010110','001110',-tD),('011010','001110',-sgn*tD)]
    H=lil_matrix((len(states),len(states)))
    for s in states:
        i=idx[s]
        H[i,i]+=U*sum(1 for x in range(L-2) if s[x:x+3]=='111')
        for a,b,amp in terms:
            k=len(a)
            for x in range(L-k+1):
                for p,q in ((a,b),(b,a)):
                    if s[x:x+k]==p:
                        s2=s[:x]+q+s[x+k:]
                        if s2 not in idx: print('LEAK',s,s2); continue
                        H[idx[s2],i]+=amp
    H=H.tocsr(); assert abs(H-H.T).max()<1e-12
    return H
def E(L,nA,nB,k=6,**kw):
    H=build(L,nA,nB,**kw)
    if H.shape[0]<400: return np.sort(np.linalg.eigvalsh(H.toarray()))[:k]
    return np.sort(eigsh(H,k=k,which='SA')[0])
L=10
print('AA L',E(L,2,0)); print('BB L+2',E(L+2,0,2)); print('AB L+1',E(L+1,1,1,k=10))
print('fixed L=12: AA',E(12,2,0)[0],'AB',E(12,1,1)[0],'BB',E(12,0,2)[0])
for U in (1,):
  print('L=18 AAAA',E(18,4,0,k=1),' L=19 AAAB',E(19,3,1,k=1),' L=20 AABB',E(20,2,2,k=1))
  print('fixed L=20: AAAA',E(20,4,0,k=1),'AAAB',E(20,3,1,k=1),'AABB',E(20,2,2,k=1),'ABBB',E(20,1,3,k=1),'BBBB',E(20,0,4,k=1))
