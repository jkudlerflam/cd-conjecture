# Hierarchy §3 check: n = 3 squeezed label chain H = sum J(P-1) + Gamma*delta(like), Gamma -> +infinity.
# Constrained limit = proper 3-colourings of the ring with swaps allowed only if no like pair is created.
# In step variables sigma_i = c_{i+1}-c_i = +-1 (mod 3) the only allowed move is +++ <-> --- (three consecutive steps).
# Check: Krylov fragmentation, ground sector, ring chord c of the ground state at L = 12..24, content (L/3,L/3,L/3).
import numpy as np, itertools, sys, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.sparse.csgraph import connected_components
def colourings(L):
    out=[]
    for c in itertools.product(range(3),repeat=L-1):
        cfg=(0,)+c
        if all(cfg[i]!=cfg[(i+1)%L] for i in range(L)) and all(cfg.count(a)==L//3 for a in range(3)):
            out.append(cfg)
    return out
def colourings_fast(L):
    # build by steps: c0 = 0 fixed then multiply by 3 rotations of colour 0? content symmetric -> do c0 in {0,1,2}
    res=[]
    for steps in itertools.product((1,2),repeat=L-1):
        c=[0]
        for s in steps: c.append((c[-1]+s)%3)
        if c[-1]==c[0]: continue
        if c.count(0)==c.count(1)==c.count(2):
            for r in range(3): res.append(tuple((x+r)%3 for x in c))
    return sorted(set(res))
L=int(sys.argv[1]); J=1.0
B=colourings_fast(L); idx={b:i for i,b in enumerate(B)}; D=len(B)
rows=[];cols=[]
for i,b in enumerate(B):
    for j in range(L):
        k=(j+1)%L; a,c=b[j],b[k]
        nb=list(b); nb[j],nb[k]=c,a
        if all(nb[x]!=nb[(x+1)%L] for x in (j-1,j,k)):
            rows.append(idx[tuple(nb)]); cols.append(i)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(D,D))
ncomp,lab=connected_components(A,directed=False)
sizes=np.bincount(lab)
H=J*A - J*L*sp.identity(D)   # diag: every bond unlike -> -J each
best=None
order=np.argsort(-sizes)
for comp in order[:6]:
    sel=np.nonzero(lab==comp)[0]
    Hc=H[sel][:,sel]
    if len(sel)<3: w=np.linalg.eigvalsh(Hc.toarray()); v=None
    else:
        w,v=(np.linalg.eigh(Hc.toarray()) if len(sel)<2000 else sla.eigsh(Hc,k=2,which='SA'))
    e=np.min(w)
    if best is None or e<best[0]-1e-9: best=(e,comp,sel)
print(f"L={L} dim={D} components={ncomp} largest sizes={sorted(sizes)[-5:]} frozen(size1)={(sizes==1).sum()}")
e,comp,sel=best
Hc=H[sel][:,sel]
w,v=np.linalg.eigh(Hc.toarray()) if len(sel)<3000 else sla.eigsh(Hc,k=3,which='SA')
o=np.argsort(w); w=w[o]; v=v[:,o]
print(f" ground component size={len(sel)} E0={w[0]:.6f} gaps={np.round(w[1:3]-w[0],5)}  E0/L+J={w[0]/L+J:.5f}")
# entanglement in colour basis
psi=v[:,0]
codes=np.array([sum(c*3**(L-1-p) for p,c in enumerate(B[s])) for s in sel])
S=[]
for l in range(1,L):
    left=codes//3**(L-l); right=codes%3**(L-l)
    lu,li=np.unique(left,return_inverse=True); ru,ri=np.unique(right,return_inverse=True)
    M=sp.csr_matrix((psi,(li,ri)),shape=(len(lu),len(ru))).toarray()
    s=np.linalg.svd(M,compute_uv=False)**2; s=s[s>1e-14]; S.append(-(s*np.log(s)).sum())
S=np.array(S); l=np.arange(1,L); x=np.log(L/np.pi*np.sin(np.pi*l/L)); m=(l>=2)&(l<=L-2)
print(" chord c (l>=2):",round(3*np.polyfit(x[m],S[m],1)[0],3), " S(L/2)=",round(S[L//2-1],4))
