# independent two-body (residues 0,1; m=4, q=1) threshold in K=0 sector: relative coordinate on a ring
# state (x1,x2) with x1 res 0, x2 res 1. Use COM momentum along T^4. Here build full real-space for N=2 and
# restrict to K=0 via symmetrisation over translations by 4.
import numpy as np, sys
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
t=1.0; V={4:-2.,5:10/3,6:14/3}
def build(L,J):
    m=4
    # basis: (a,b) a in res0, b in res1, cyclic gap b-a mod L =g, both gaps >=4; quotient by T^4: fix a=0
    # rep: a=0, b=g with g%4==1, 4<=g<=L-4
    gs=[g for g in range(5,L-3) if g%4==1]
    idx={g:i for i,g in enumerate(gs)}
    rows=[];cols=[];vals=[]
    def diag(g): return 4*t+V.get(g,0)+V.get(L-g,0)
    for g in gs:
        i=idx[g]; rows.append(i);cols.append(i);vals.append(diag(g))
        # hops by +-4 of either particle -> relative g +-4 (K=0: phase 1)
        for dg in (4,-4,4,-4):
            g2=g+dg
            if g2 in idx: rows.append(idx[g2]);cols.append(i);vals.append(-t)
        # exchange: pair (x,x+5)->(x+1,x+8): consecutive pair with gap 5, left particle at x.
        # residues: left res r, right r+1 -> new left r+1 at x+1, right r at x+8 => labels swap order.
        # For our basis (a res0 at 0, b res1 at g): gap from a to b is g, gap from b to a is L-g.
        # move on (a,b) if g==5: a->+1,b->+3? use generic: (gfrom,d1,d2) and reverse
        for (g0,d1,d2) in [(5,1,3),(5,-3,-1),(7,-1,-3),(7,3,1)]:
            # pair (a,b) left=a
            if g==g0:
                na=d1; nb=g+d2  # new positions of particle a (res0->res1!) hmm residue changes
                # new configuration positions {na,nb}; particle originally res0 now at na with res na%4
                res={na%4:na, nb%4:nb}
                if set(res)=={0,1}:
                    gn=(res[1]-res[0])%L
                    if gn in idx: rows.append(idx[gn]);cols.append(i);vals.append(-J)
            # pair (b,a) left=b gap L-g
            if L-g==g0:
                nb=g+d1; na=g+(L-g)+d2
                res={nb%4:nb%L, na%4:na%L}
                if set(res)=={0,1}:
                    gn=(res[1]-res[0])%L
                    if gn in idx: rows.append(idx[gn]);cols.append(i);vals.append(-J)
    H=coo_matrix((vals,(rows,cols)),shape=(len(gs),)*2).toarray()
    return H
for L in [64,192,400,800]:
    for s in (1,-1):
        H=build(L,s*1.0); 
        assert np.allclose(H,H.T),np.abs(H-H.T).max()
        f=lambda J: np.linalg.eigvalsh(build(L,s*J))[0]
        lo,hi=0.5,4
        for _ in range(50):
            mid=(lo+hi)/2
            if f(mid)>0: lo=mid
            else: hi=mid
        print(L,s,lo)
print('sqrt(8/3)',np.sqrt(8/3))
