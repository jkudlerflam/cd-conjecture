# Independent re-implementation of antisym's rank-by-order check (s=2, g=1 and s=1,g=1/2).
# P-space: object letters {1,2} at fixed sites, background 0 elsewhere; H = (1-P) + lam*sum v (v random symmetric 16x16).
# Exact H_eff by Bloch projection of the m lowest eigenvectors + symmetric orthonormalisation (Loewdin), realigned
# across x|y, identity parts removed; singular value exponents across lam -> order.
import numpy as np, itertools, sys, scipy.sparse as sp, scipy.sparse.linalg as sla
s=int(sys.argv[1]); g=int(sys.argv[2]); seed=int(sys.argv[3]); kind=sys.argv[4]
rng=np.random.default_rng(1000+seed)
v=rng.normal(size=(16,16)); v=(v+v.T)/2
if kind=='stoq':
    off=~np.eye(16,dtype=bool); v[off]=-np.abs(v[off]); v=(v+v.T)/2
L=2*s+g+2; xs=list(range(1,1+s)); ys=list(range(1+s+g,1+2*s+g)); n=2**s; m=n*n
words=list(itertools.product([1,2],repeat=s))
pid=[]
for a in words:
    for b in words:
        cfg=[0]*L
        for k,q in enumerate(xs): cfg[q]=a[k]
        for k,q in enumerate(ys): cfg[q]=b[k]
        pid.append(int(''.join(map(str,cfg)),4))
N=4**L; dq=np.ones(N); dq[pid]=0
V=sum(sp.kron(sp.kron(sp.identity(4**i),sp.csr_matrix(v)),sp.identity(4**(L-i-2))) for i in range(L-1)).tocsr()
lams=[0.004,0.008,0.016]; svs=[]; signs=[]
for lam in lams:
    H=sp.diags(dq)+lam*V
    w,U=sla.eigsh(H,k=m+4,which='SA',tol=1e-14) if N>5000 else np.linalg.eigh(H.toarray())
    o=np.argsort(w); w=w[o][:m]; U=U[:,o][:,:m]
    A=U[pid,:]; G=A@A.T; e,Z=np.linalg.eigh(G); Gi=Z@np.diag(e**-0.5)@Z.T
    Heff=Gi@A@np.diag(w)@A.T@Gi; Heff=(Heff+Heff.T)/2
    R=Heff.reshape(n,n,n,n).transpose(0,2,1,3).reshape(m,m)
    u=np.eye(n).reshape(-1)/np.sqrt(n); Pc=np.eye(m)-np.outer(u,u)
    svs.append(np.linalg.svd(Pc@R@Pc,compute_uv=False))
    off=Heff-np.diag(np.diag(Heff)); signs.append(off.max())
svs=np.array(svs)
ex=np.log(svs[2]/svs[1])/np.log(2)
print(f"s={s} g={g} {kind} seed={seed}: lemma full-swap order >= {2*s+g-1}; max offdiag(H_eff) per lam={np.round(signs,12)}")
ords=np.round(ex).astype(int)
for k in range(1,9):
    print(f"  rank with order<={k}: {(ords<=k).sum()}  (sv>1e-13: {(svs[0]>1e-13).sum()})" if k<8 else "",end="\n" if k<8 else "")
print("  exponents:",np.round(ex,2)); print("  sv at lam0:",np.array2string(svs[0],precision=2))
