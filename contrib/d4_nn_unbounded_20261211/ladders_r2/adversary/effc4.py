"""Adversary's own m=4 leading ladder model with contacts, written from the definitions in
candidates/r2_mixing_contacts.py docstring (no teammate code):
 leg (units r^6): hard-core, same-leg separations 1,2,3 forbidden; hop +-4 amplitude -1;
   diag +2 per particle, -2 per pair at distance 4, +10/3 at 5, +14/3 at 6.
 inter-leg: tau rung hop A_x<->B_x; W nA(x)nB(x); Vp nA(x)nB(x+1); Vm nB(x)nA(x+1);
   X (|B_x A_{x+1}><A_x B_{x+1}| + h.c.).  Residue content over both legs conserved.
API: ground(L, content, pars, k) -> lowest k energies; also returns basis/H/eigvec when full=True."""
import numpy as np, itertools
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
m=4
def leg_valid(s,L):
    return all(((x+r)%L) not in s for x in s for r in (1,2,3))
def leg_diag(s,L):
    e=2.0*len(s)
    for x in s:
        if (x+4)%L in s: e-=2
        if (x+5)%L in s: e+=10/3
        if (x+6)%L in s: e+=14/3
    return e
def basis(L,content):
    per_res=[[(leg,x) for leg in (0,1) for x in range(r,L,m)] for r in range(m)]
    out=[]
    def rec(r,ch):
        if r==m:
            A=frozenset(x for l,x in ch if l==0); B=frozenset(x for l,x in ch if l==1)
            if leg_valid(A,L) and leg_valid(B,L): out.append((A,B))
            return
        for comb in itertools.combinations(per_res[r],content[r]): rec(r+1,ch+list(comb))
    rec(0,[]); return out
def build(L,content,p):
    tau=p.get('tau',0);W=p.get('W',0);Vp=p.get('Vp',0);Vm=p.get('Vm',0);X=p.get('X',0);mu=p.get('mu',0)
    B=basis(L,content); idx={b:i for i,b in enumerate(B)}; R=[];C=[];V=[]
    def add(st,i,v):
        j=idx.get(st)
        if j is not None: R.append(j);C.append(i);V.append(v)
    for i,(A,Bs) in enumerate(B):
        d=leg_diag(A,L)+leg_diag(Bs,L)-mu*(len(A)+len(Bs))
        for x in A:
            if x in Bs: d+=W
            if (x+1)%L in Bs: d+=Vp
            if (x-1)%L in Bs: d+=Vm
        R.append(i);C.append(i);V.append(d)
        for leg in (0,1):
            S=A if leg==0 else Bs; O=Bs if leg==0 else A
            for x in S:
                for dd in (4,-4):
                    y=(x+dd)%L
                    if y in S: continue
                    ns=(S-{x})|{y}
                    add((ns,O) if leg==0 else (O,ns),i,-1.0)
                if tau and x not in O:
                    ns=S-{x}; no=O|{x}
                    add((ns,no) if leg==0 else (no,ns),i,tau)
        if X:
            for x in range(L):
                y=(x+1)%L
                if x in A and y in Bs and x not in Bs and y not in A:   # A_x B_y -> B_x A_y
                    add(((A-{x})|{y},(Bs-{y})|{x}),i,X)
                if x in Bs and y in A and x not in A and y not in Bs:   # B_x A_y -> A_x B_y
                    add(((A-{y})|{x},(Bs-{x})|{y}),i,X)
    n=len(B); H=coo_matrix((V,(R,C)),shape=(n,n)).tocsr()
    return B,H
def ground(L,content,p,k=1,vec=False):
    B,H=build(L,content,p)
    if abs(H-H.T).max()>1e-12: raise RuntimeError('not hermitian')
    if H.shape[0]<600:
        e,v=np.linalg.eigh(H.toarray()); e=e[:k]; v=v[:,:k]
    else:
        e,v=eigsh(H,k=k,which='SA',tol=1e-10); o=np.argsort(e); e=e[o]; v=v[:,o]
    return (e,B,v) if vec else e
