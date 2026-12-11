"""Adversary's own leading ladder model with contacts, m=3 or 4, numba (no teammate code). Units: r^6.
Leg m=4: forbidden seps {1,2,3}; hop +-4 amp -1; diag 2N -2 D4 +10/3 D5 +14/3 D6.
Leg m=3 (t=128/3): forbidden seps {1,2,4}; hop +-3 amp -t; diag 2tN -2t D3 + 8 sum n_j n_{j+8}(1-n_{j+3})(1-n_{j+5}).
 (m=3 leg checked against the literal qubit leg at L=12, r=0.06,0.03: max dev 14.3, 3.6, i.e. O(r^2).)
Inter-leg: tau rung hop; W nA(x)nB(x); Vp nA(x)nB(x+1); Vm nB(x)nA(x+1); X (|B_x A_x+1><A_x B_x+1| + h.c.)
Optional phenomenological lam * (same-leg pairs at distance m) = lam D_m per leg (NOT a NN d=4 term).
Sector: residue content over both legs; optional momentum by T^m not used (all momenta)."""
import numpy as np, itertools
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
FORB={3:(1,2,4),4:(1,2,3)}
T3=128/3
def leg_configs(L,m,Nmax):
    """all leg bitmasks with <= Nmax particles and no forbidden separations (ring)."""
    out=[0]; forb=FORB[m]
    def rec(start,s,n):
        for x in range(start,L):
            ok=True
            for d in forb:
                if (s>>((x-d)%L))&1 or (s>>((x+d)%L))&1: ok=False;break
            if ok:
                u=s|(1<<x); out.append(u)
                if n+1<Nmax: rec(x+1,u,n+1)
    rec(0,0,0); return np.array(sorted(out),dtype=np.int64)
def content(s,L,m):
    c=[0]*m
    for x in range(L):
        if (s>>x)&1: c[x%m]+=1
    return tuple(c)
def basis(L,m,cont):
    legs=leg_configs(L,m,sum(cont))
    byc={}
    for s in legs: byc.setdefault(content(int(s),L,m),[]).append(int(s))
    A=[];B=[]
    for ca,la in byc.items():
        cb=tuple(x-y for x,y in zip(cont,ca))
        if cb in byc:
            for a in la:
                for b in byc[cb]: A.append(a);B.append(b)
    A=np.array(A,dtype=np.int64);B=np.array(B,dtype=np.int64)
    o=np.lexsort((B,A)); return A[o],B[o]
@njit(cache=True)
def bit(s,x,L): return (s>>(x%L))&1
@njit(cache=True)
def legdiag(s,L,m,lam=0.0):
    e=0.0
    for x in range(L):
        if bit(s,x,L):
            if m==4:
                e+=2-2*bit(s,x+4,L)+10/3*bit(s,x+5,L)+14/3*bit(s,x+6,L)+lam*bit(s,x+4,L)
            else:
                t=128/3
                e+=2*t-2*t*bit(s,x+3,L)+8*bit(s,x+8,L)*(1-bit(s,x+3,L))*(1-bit(s,x+5,L))+lam*bit(s,x+3,L)
    return e
@njit(cache=True)
def legok(s,L,m):
    for x in range(L):
        if bit(s,x,L):
            if m==4:
                if bit(s,x+1,L) or bit(s,x+2,L) or bit(s,x+3,L): return False
            else:
                if bit(s,x+1,L) or bit(s,x+2,L) or bit(s,x+4,L): return False
    return True
@njit(cache=True)
def find(A,B,a,b):
    lo=0;hi=len(A)
    while lo<hi:
        mid=(lo+hi)//2
        if A[mid]<a or (A[mid]==a and B[mid]<b): lo=mid+1
        else: hi=mid
    if lo<len(A) and A[lo]==a and B[lo]==b: return lo
    return -1
@njit(cache=True)
def build_nb(A,B,L,m,tau,W,Vp,Vm,X,mu,lam):
    n=len(A); R=[];C=[];V=[]
    th=-1.0 if m==4 else -128/3
    for i in range(n):
        a=A[i];b=B[i]
        d=legdiag(a,L,m,lam)+legdiag(b,L,m,lam)
        for x in range(L):
            na=bit(a,x,L);nb_=bit(b,x,L)
            d+=-mu*(na+nb_)+W*na*nb_+Vp*na*bit(b,x+1,L)+Vm*nb_*bit(a,x+1,L)
        R.append(i);C.append(i);V.append(d)
        for leg in range(2):
            s=a if leg==0 else b; o=b if leg==0 else a
            for x in range(L):
                if bit(s,x,L)==0: continue
                for dd in (m,-m):
                    y=(x+dd)%L
                    if bit(s,y,L): continue
                    u=s^(1<<x)^(1<<y)
                    if not legok(u,L,m): continue
                    j=find(A,B,u,o) if leg==0 else find(A,B,o,u)
                    if j>=0: R.append(j);C.append(i);V.append(th)
                if tau!=0 and bit(o,x,L)==0:
                    u=s^(1<<x); w=o|(1<<x)
                    j=find(A,B,u,w) if leg==0 else find(A,B,w,u)
                    if j>=0: R.append(j);C.append(i);V.append(tau)
        if X!=0:
            for x in range(L):
                y=(x+1)%L
                if bit(a,x,L) and bit(b,y,L) and not bit(b,x,L) and not bit(a,y,L):
                    j=find(A,B,a^(1<<x)^(1<<y),b^(1<<y)^(1<<x))
                    if j>=0: R.append(j);C.append(i);V.append(X)
                if bit(b,x,L) and bit(a,y,L) and not bit(a,x,L) and not bit(b,y,L):
                    j=find(A,B,a^(1<<y)^(1<<x),b^(1<<x)^(1<<y))
                    if j>=0: R.append(j);C.append(i);V.append(X)
    return np.array(R),np.array(C),np.array(V)
def ham(L,m,cont,p):
    A,B=basis(L,m,cont)
    R,C,V=build_nb(A,B,L,m,p.get('tau',0.),p.get('W',0.),p.get('Vp',0.),p.get('Vm',0.),p.get('X',0.),p.get('mu',0.),p.get('lam',0.))
    H=csr_matrix((V,(R,C)),shape=(len(A),len(A)))
    return A,B,H
def ground(L,m,cont,p,k=1,vec=False):
    A,B,H=ham(L,m,cont,p)
    if H.shape[0]<800:
        e,v=np.linalg.eigh(H.toarray()); e=e[:k];v=v[:,:k]
    else:
        e,v=eigsh(H,k=k,which='SA',tol=1e-9); o=np.argsort(e); e=e[o]; v=v[:,o]
    return (e,A,B,v) if vec else e
