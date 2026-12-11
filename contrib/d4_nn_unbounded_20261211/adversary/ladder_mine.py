"""Independent implementation of the leading ladder model (constructions_quantum 1a/1c) from its definition:
leg (q=1, m=4): hard-core particles, same-leg separations 1,2,3 forbidden; hop by +-4 amplitude -1;
diag: -2 per same-leg pair at distance 4, +10/3 at 5, +14/3 at 6, +2 per particle.
Rung hop tau between A_x and B_x when allowed; residue content (x mod 4 counts over both legs) conserved.
Scans residue contents at fixed N and several tau to look for any mixing preference."""
import numpy as np, itertools, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
m=4
def leg_valid(occ,L):
    s=set(occ)
    return all(((x+r)%L) not in s for x in occ for r in (1,2,3))
def leg_diag(occ,L):
    s=set(occ); e=2.0*len(occ)
    for x in occ:
        if (x+4)%L in s: e-=2
        if (x+5)%L in s: e+=10/3
        if (x+6)%L in s: e+=14/3
    return e
def basis(L,content):
    N=sum(content); out=[]
    sites=[(leg,x) for leg in (0,1) for x in range(L)]
    # choose positions by residue
    per_res=[]
    for r in range(m):
        per_res.append([ (leg,x) for leg in (0,1) for x in range(r,L,m)])
    def rec(r,chosen):
        if r==m:
            A=tuple(sorted(x for l,x in chosen if l==0)); B=tuple(sorted(x for l,x in chosen if l==1))
            if leg_valid(A,L) and leg_valid(B,L): out.append((A,B))
            return
        for comb in itertools.combinations(per_res[r],content[r]):
            rec(r+1,chosen+list(comb))
    rec(0,[]); return out
def ground(L,content,tau,k=1):
    B=basis(L,content); idx={b:i for i,b in enumerate(B)}; rr=[];cc=[];vv=[]
    for i,(A,Bl) in enumerate(B):
        rr.append(i);cc.append(i);vv.append(leg_diag(A,L)+leg_diag(Bl,L))
        for leg,occ,other in ((0,A,Bl),(1,Bl,A)):
            s=set(occ)
            for x in occ:
                for d in (4,-4):
                    y=(x+d)%L
                    if y in s: continue
                    new=tuple(sorted((s-{x})|{y}))
                    st=(new,other) if leg==0 else (other,new)
                    if st in idx: rr.append(idx[st]);cc.append(i);vv.append(-1.0)
                if x not in set(other):
                    na=tuple(sorted(s-{x})); nb=tuple(sorted(set(other)|{x}))
                    st=(na,nb) if leg==0 else (nb,na)
                    if st in idx: rr.append(idx[st]);cc.append(i);vv.append(tau)
    n=len(B); H=coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsr()
    H=(H+H.T)/2  # rung/hop entries were added from both ends; symmetrise check
    if n<400: return np.linalg.eigvalsh(H.toarray())[0],n
    return eigsh(H,k=1,which='SA')[0][0],n
if __name__=="__main__":
    # reproduce their table entries (tau sign: their rung term is +tau*(s+s- + h.c.) times r^6)
    print("L=32 N=4 tau=3: (4,0,0,0)",ground(32,(4,0,0,0),3.0),"(1,1,1,1)",ground(32,(1,1,1,1),3.0),flush=True)
    for tau in (0.1,0.5,1.0,3.0,10.0):
        r=[ground(32,c,tau)[0] for c in ((2,0,0,0),(1,1,0,0),(1,0,1,0))]
        r4=[ground(24,c,tau)[0] for c in ((4,0,0,0),(2,2,0,0),(2,0,2,0),(1,1,1,1),(3,1,0,0))]
        print(f"tau={tau}: L=32 N=2 [same,dres1,dres2]="+str(np.round(r,4))+f"  L=24 N=4 [4000,2200,2020,1111,3100]="+str(np.round(r4,4)),flush=True)
