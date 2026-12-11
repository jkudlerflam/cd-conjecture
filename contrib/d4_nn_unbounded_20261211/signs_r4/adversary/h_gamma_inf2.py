# Vectorised version of h_gamma_inf.py (same model: n=3 label chain, Gamma=+inf, J(P-1), ring, content (L/3)^3).
import numpy as np, sys, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.sparse.csgraph import connected_components
L=int(sys.argv[1])
bits=((np.arange(2**(L-1),dtype=np.int64)[:,None]>>np.arange(L-1))&1).astype(np.int8)+1  # steps 1 or 2
c=np.zeros((len(bits),L),np.int8); c[:,1:]=np.cumsum(bits,1)%3
ok=c[:,-1]!=0
c=c[ok]
cnt=np.stack([(c==a).sum(1) for a in range(3)],1); ok=(cnt==L//3).all(1); c=c[ok]
c=np.concatenate([(c+r)%3 for r in range(3)]).astype(np.int64)
pw=3**np.arange(L-1,-1,-1); codes=c@pw; o=np.argsort(codes); codes=codes[o]; c=c[o]; D=len(codes)
rows=[];cols=[]
for j in range(L):
    k=(j+1)%L; jm=(j-1)%L; kp=(k+1)%L
    a=c[:,j]; b=c[:,k]
    m=(c[:,jm]!=b)&(a!=c[:,kp])   # after swap: neighbours jm-b, a-kp must be unlike (a!=b always)
    new=codes[m]+(b[m]-a[m])*pw[j]+(a[m]-b[m])*pw[k]
    rows.append(np.searchsorted(codes,new)); cols.append(np.nonzero(m)[0])
r=np.concatenate(rows); cl=np.concatenate(cols)
A=sp.csr_matrix((np.ones(len(r)),(r,cl)),shape=(D,D))
nc,lab=connected_components(A,directed=False); sizes=np.bincount(lab)
big=np.argmax(sizes); sel=np.nonzero(lab==big)[0]
Hc=A[sel][:,sel]-L*sp.identity(len(sel))
w,v=sla.eigsh(Hc,k=3,which='SA',tol=1e-10); o=np.argsort(w); w=w[o]; v=v[:,o]
# check other big components do not have lower energy
others=np.argsort(-sizes)[1:4]
eo=[sla.eigsh(A[np.nonzero(lab==q)[0]][:,np.nonzero(lab==q)[0]]-L*sp.identity(sizes[q]),k=1,which='SA')[0][0] if sizes[q]>3 else 0 for q in others]
psi=v[:,0]; cc=codes[sel]
S=[]
for l in range(1,L):
    left=cc//3**(L-l); right=cc%3**(L-l)
    lu,li=np.unique(left,return_inverse=True); ru,ri=np.unique(right,return_inverse=True)
    M=sp.coo_matrix((psi,(li,ri)),shape=(len(lu),len(ru))).toarray()
    s=np.linalg.svd(M,compute_uv=False)**2; s=s[s>1e-14]; S.append(-(s*np.log(s)).sum())
S=np.array(S); l=np.arange(1,L); x=np.log(L/np.pi*np.sin(np.pi*l/L)); m=(l>=2)&(l<=L-2)
print(f"L={L} dim={D} comps={nc} largest={sizes[big]} E0={w[0]:.6f} next comps E0={np.round(eo,4)} L*gap={L*(w[1]-w[0]):.3f} chord c={3*np.polyfit(x[m],S[m],1)[0]:.3f} S(L/2)={S[L//2-1]:.4f}",flush=True)
