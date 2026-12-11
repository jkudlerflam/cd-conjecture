# Own ring ED for the q=3 word model (hard-core, gaps>=3 and !=4), composition sector, all momenta.
import sys, itertools, numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
L=int(sys.argv[1]); comp=tuple(int(c) for c in sys.argv[2]); J=float(sys.argv[3]); Js=J if len(sys.argv)<5 else float(sys.argv[4])
N=sum(comp)
V={3:-2.0,5:-2.0,7:-2.0}  # units of t; V8 = 8 - 8 = 0
def ok(xs):
    xs=sorted(xs)
    if len(set(xs))<len(xs): return None
    for i in range(len(xs)):
        g=(xs[(i+1)%len(xs)]-xs[i])%L or L
        if g<3 or g==4: return None
    return tuple(xs)
def compo(xs):
    c=[0,0,0]
    for x in xs: c[x%3]+=1
    return tuple(c)
# enumerate
states=[]
def rec(xs):
    if len(xs)==N:
        if ok(xs) and compo(xs)==comp: states.append(tuple(xs))
        return
    start=xs[-1]+3 if xs else 0
    for j in range(start,L):
        if xs and (j-xs[-1]==4): continue
        rec(xs+[j])
rec([])
idx={s:i for i,s in enumerate(states)}; n=len(states); print('dim',n)
R=[];C=[];D=[]
for a,s in enumerate(states):
    e=2*N
    for i in range(N):
        g=(s[(i+1)%N]-s[i])%L or L; e+=V.get(g,0.0)
    R.append(a);C.append(a);D.append(e)
    S=set(s)
    for i,x in enumerate(s):
        for d in (3,-3):
            y=(x+d)%L; ns=ok([z for z in s if z!=x]+[y])
            if ns: R.append(idx[ns]);C.append(a);D.append(-1.0)
    for x in s:
        y=(x+5)%L
        if y in S:
            for (d1,d2,amp) in ((2,4,J),(-4,-2,J),(-1,1,Js)):
                ns=ok([z for z in s if z not in (x,y)]+[(x+d1)%L,(y+d2)%L])
                if ns: R+= [idx[ns],a]; C+=[a,idx[ns]]; D+=[-amp,-amp]
H=sparse.coo_matrix((D,(R,C)),shape=(n,n)).tocsr()
print('herm',abs(H-H.T).max())
w=eigsh(H,k=2,which='SA',tol=1e-12)[0]
print(L,comp,J,'E0/t=',np.sort(w))
