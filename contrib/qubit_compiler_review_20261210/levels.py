# Enumerate occurrence patterns on a ring for l∤L, build exact multiset of levels; test "every level >= L*2^r fold".
import numpy as np, itertools, sys
from collections import Counter
def openspec(g,d,n):
    if n<=1: return np.zeros(d**n)
    H=np.zeros((d**n,d**n),complex)
    for k in range(n-1): H+=np.kron(np.kron(np.eye(d**k),g),np.eye(d**(n-k-2)))
    return np.linalg.eigvalsh(H)
def gapcount(g,code,l,prev,nxt):
    # number of binary strings of length g such that no window fully inside the gap is a codeword
    if g<l: return 2**g
    S=set(code); c=0
    for s in itertools.product('01',repeat=g):
        s=''.join(s)
        if not any(s[i:i+l] in S for i in range(g-l+1)): c+=1
    return c
def levels(h,code,L,K):
    d=len(code); l=len(code[0]); lam=np.linalg.eigvalsh(h).max(); g=h-lam*np.eye(d*d)
    cache={}
    def spec(n):
        if n not in cache: cache[n]=openspec(g,d,n)
        return cache[n]
    tot=Counter()
    # position sets with cyclic spacing >= l
    def rec(pos,start):
        yield list(pos)
        for p in range(start,L):
            if pos and p-pos[-1]<l: continue
            if pos and (pos[0]+L)-p<l: continue
            pos.append(p); yield from rec(pos,p+1); pos.pop()
    for pos in rec([],0):
        n=len(pos)
        if n==0:
            S=set(code);mult=sum(1 for b in itertools.product('01',repeat=L) if not any((''.join(b)*2)[i:i+l] in S for i in range(L))); tot[round(K*L,8)]+=mult; continue
        gaps=[(pos[(k+1)%n]-pos[k])%L - l if n>1 else L-l for k in range(n)]
        if n>1 and all(x==0 for x in gaps): R=0
        else:
            R=sum(1 for x in gaps if x>0)
        # runs: split at gaps>0
        k0=next((k for k in range(n) if gaps[k]>0),None)
        runs=[]
        if k0 is None: runs=None
        else:
            cur=0
            for t in range(1,n+1):
                k=(k0+t)%n; cur+=1
                if gaps[k]>0: runs.append(cur); cur=0
        P=R+L-n*l
        gm=1
        for x in gaps:
            if x>0: gm*=gapcount(x,code,l,None,None)
        if runs is None: continue  # legal (l|L only)
        E=np.zeros(1)
        for r_ in runs: E=(E[:,None]+spec(r_)[None,:]).ravel()
        for e in E: tot[round(K*P+e,8)]+=gm
    return tot
if __name__=="__main__":
    rng=np.random.default_rng(5)
    A=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); h2=(A+A.conj().T)/2
    X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]); heis=np.kron(X,X)+np.kron(Y,Y)+np.kron(Z,Z)
    for name,h,code,L in [('d=1 l=3',np.zeros((1,1)),['001'],8),('rand d=2 l=5',h2,['00011','01011'],12),
                          ('rand d=2 l=5',h2,['00011','01011'],22),('heis l=5',heis,['00011','01011'],22)]:
        l=len(code[0]); r=L%l; K=0.5
        t=levels(h,code,L,K); assert sum(t.values())==2**L, (sum(t.values()),2**L)
        bad=[(e,m) for e,m in sorted(t.items()) if m< L*2**r]
        print(name,'L',L,'L*2^r',L*2**r,'nlevels',len(t),'levels below bound:',len(bad),bad[:4])
