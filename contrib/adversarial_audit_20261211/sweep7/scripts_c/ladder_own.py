# Own ED of m=3 leading two-leg residue ladder, written from the physical description (no repo imports).
import sys, itertools, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
t=128/3; L=int(sys.argv[1]); cont=tuple(int(c) for c in sys.argv[2])
V=float(sys.argv[3]) if len(sys.argv)>3 else -2.2
tau=t; W=10*t; X=-2*t; Vp=Vm=V*t
FORB=(1,2,4)
def occ(s): return [j for j in range(L) if s>>j&1]
def valid(s): return all(not (s>>((j+r)%L)&1) for j in occ(s) for r in FORB)
def rescont(s):
    c=[0,0,0]
    for j in occ(s): c[j%3]+=1
    return tuple(c)
# leg states with particles count <= sum(cont)
Nt=sum(cont)
legs=[]
for n in range(Nt+1):
    for js in itertools.combinations(range(L),n):
        s=sum(1<<j for j in js)
        if valid(s): legs.append(s)
legset=set(legs)
def bit(s,j): return s>>(j%L)&1
def legdiag(s):
    o=occ(s); d3=sum(bit(s,j+3) for j in o)
    g=sum(bit(s,j+8)*(1-bit(s,j+3))*(1-bit(s,j+5)) for j in o)
    return -2*t*d3+8*g+2*t*len(o)
def leghops(s):
    for j in occ(s):
        for r in (3,-3):
            k=(j+r)%L
            if not bit(s,k):
                d=s^(1<<j)^(1<<k)
                if d in legset: yield d,-t
byc={}
for s in legs: byc.setdefault(rescont(s),[]).append(s)
B=[]
for ca,la in byc.items():
    cb=tuple(x-y for x,y in zip(cont,ca))
    if cb in byc: B+=[(a,b) for a in la for b in byc[cb]]
pos={p:i for i,p in enumerate(B)}
R=[];C=[];Vv=[]
def rot1(s): return ((s<<1)|(s>>(L-1)))&((1<<L)-1)  # bit j -> j+1
for c,(a,b) in enumerate(B):
    for a2,amp in leghops(a):
        r=pos.get((a2,b))
        if r is not None: R.append(r);C.append(c);Vv.append(amp)
    for b2,amp in leghops(b):
        r=pos.get((a,b2))
        if r is not None: R.append(r);C.append(c);Vv.append(amp)
    d=legdiag(a)+legdiag(b)+W*bin(a&b).count('1')
    # Vp: A at x, B at x+1 ; Vm: B at x, A at x+1
    d+=Vp*sum(bit(a,x)*bit(b,x+1) for x in range(L))+Vm*sum(bit(b,x)*bit(a,x+1) for x in range(L))
    R.append(c);C.append(c);Vv.append(d)
    for j in range(L):
        if bit(a,j) and not bit(b,j):
            r=pos.get((a^(1<<j),b|(1<<j)))
            if r is not None: R.append(r);C.append(c);Vv.append(tau)
        if bit(b,j) and not bit(a,j):
            r=pos.get((a|(1<<j),b^(1<<j)))
            if r is not None: R.append(r);C.append(c);Vv.append(tau)
        k=(j+1)%L
        if bit(a,j) and bit(b,k) and not bit(b,j) and not bit(a,k):
            r=pos.get((a^(1<<j)^(1<<k),b^(1<<j)^(1<<k)))
            if r is not None: R+=[r,c];C+=[c,r];Vv+=[X,X]
H=coo_matrix((Vv,(R,C)),shape=(len(B),)*2).tocsr()
print('herm err',abs(H-H.T).max())
e=eigsh(H,k=1,which='SA',tol=1e-12)[0][0]/t
print(L,cont,'dim',len(B),'E0/t %.9f'%e)
