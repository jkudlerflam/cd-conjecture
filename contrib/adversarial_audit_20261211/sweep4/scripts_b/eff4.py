"""Independent order-4 effective operator for the NN qubit hierarchy (auditor's own code).
Bond (sites j,j+1): v n n + u/2(n1+1n) + [t sm_j sp_{j+1} + p sp sp + f/2(sp1+1sp) + a n sp + b sp n + h.c.]
sp=|1><0|. Nested static Schur: P=ker H0 (occupation), P2=numerical null space of S2 (basis independent),
K4 = S4|P2 - S3^dag S2^+ S3 restricted to P2 (static, E=0)."""
import numpy as np, itertools
from scipy import sparse

n=np.diag([0.,1.]); I2=np.eye(2); sp=np.array([[0,0],[1,0]],complex); sm=sp.T.copy()

def mybond(v=0,u=0,t=0,p=0,f=0,a=0,b=0):
    h=v*np.kron(n,n)+u/2*(np.kron(n,I2)+np.kron(I2,n))
    z=t*np.kron(sm,sp)+p*np.kron(sp,sp)+f/2*(np.kron(sp,I2)+np.kron(I2,sp))+a*np.kron(n,sp)+b*np.kron(sp,n)
    return (h+z+z.conj().T).astype(complex)

def embed(L,h):
    # sum_j h_{j,j+1} on ring; site j is bit j; local basis index = 2*n_j + n_{j+1}
    dim=1<<L; M=sparse.csr_matrix((dim,dim),dtype=complex)
    s=np.arange(dim)
    hs=sparse.csr_matrix(h)
    for j in range(L):
        k=(j+1)%L
        nj=(s>>j)&1; nk=(s>>k)&1; loc=2*nj+nk; rest=s&~((1<<j)|(1<<k))
        R=[];C=[];V=[]
        for r in range(4):
            for c in range(4):
                if h[r,c]!=0:
                    m=loc==c
                    R.append(rest[m]|((r>>1)<<j)|((r&1)<<k)); C.append(s[m]); V.append(np.full(m.sum(),h[r,c]))
        if not V: continue
        M=M+sparse.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(dim,dim))
    return M

def jets(q,extra=None):
    J={0:dict(v=1.),1:dict(a=1.,b=-1.),2:dict(u=2.,t=-1.,p=q),3:{},4:dict(u=-(4+4*q+2*q*q),t=2+2*q,s=q*q)}
    if extra:
        for k,d in extra.items():
            for key,val in d.items(): J.setdefault(k,{}); J[k][key]=J[k].get(key,0)+val
    return J

def Hs(L,J,order=4):
    out=[]
    for k in range(order+1):
        d=dict(J.get(k,{})); s=d.pop('s',0)
        M=embed(L,mybond(**d)) if d else sparse.csr_matrix((1<<L,1<<L),dtype=complex)
        out.append((M+s*L*sparse.identity(1<<L,format='csr')).tocsr())
    return out

def series_schur(H,keep):
    """Schur complement of H(eps) onto 'keep' with H[0] vanishing on keep, H[0] PD on rest, as series.
    Coefficients via geometric series of C^{-1}. Dense."""
    dim=H[0].shape[0]; rem=np.setdiff1d(np.arange(dim),keep)
    dn=lambda M: M.toarray() if sparse.issparse(M) else M
    A=[dn(h[keep][:,keep]) if sparse.issparse(h) else h[np.ix_(keep,keep)] for h in H]
    B=[dn(h[keep][:,rem]) if sparse.issparse(h) else h[np.ix_(keep,rem)] for h in H]
    C=[dn(h[rem][:,rem]) if sparse.issparse(h) else h[np.ix_(rem,rem)] for h in H]
    D=C[0]; Di=np.linalg.inv(D)
    N=len(H)
    # Cinv series: G_0=Di, G_n = -Di sum_{k=1..n} C_k G_{n-k}
    G=[Di]
    for m in range(1,N):
        acc=np.zeros_like(Di)
        for k in range(1,m+1): acc+=C[k]@G[m-k]
        G.append(-Di@acc)
    S=[]
    for m in range(N):
        s=A[m].copy()
        for i in range(N):
            for j in range(N):
                for g in range(N):
                    if i+j+g==m and i<N and j<N: s-=B[i]@G[g]@B[j].conj().T
        S.append(s)
    return S

def hierarchy(L,J):
    H=Hs(L,J,4)
    d0=np.asarray(H[0].diagonal()).real
    assert abs(H[0]-sparse.diags(H[0].diagonal())).max()<1e-12
    P=np.flatnonzero(abs(d0)<1e-9)
    # restrict H to sparse-safe; compute via dense on needed blocks: P plus its neighbourhood is all of space -> use sparse trick
    # B_k: P x rem; since D diagonal we can do sparse here
    rem=np.setdiff1d(np.arange(1<<L),P); Di=sparse.diags(1/d0[rem])
    A=[h[P][:,P].toarray() for h in H]; B=[h[P][:,rem].tocsr() for h in H]; C=[h[rem][:,rem].tocsr() for h in H]
    G=[Di]
    for m in range(1,5):
        acc=sum((C[k]@G[m-k] for k in range(1,m+1)),sparse.csr_matrix(G[0].shape,dtype=complex))
        G.append((-Di@acc).tocsr())
    S=[]
    for m in range(5):
        s=A[m].astype(complex).copy()
        for i in range(5):
            for g in range(5):
                j=m-i-g
                if 0<=j<5: s-=(B[i]@G[g]@B[j].conj().T).toarray() if True else 0
        S.append(s)
    return P,S

def stage2(P,S,tol=1e-8):
    S2=S[2]; herm=np.abs(S2-S2.conj().T).max()
    w,V=np.linalg.eigh((S2+S2.conj().T)/2)
    ker=V[:,abs(w)<tol]; ran=V[:,abs(w)>=tol]
    # Schur onto ker in rotated basis
    U=np.hstack([ker,ran]); nk=ker.shape[1]
    T=[U.conj().T@s@U for s in S[2:]]
    keep=np.arange(nk)
    K=series_schur(T,keep)
    return dict(S1=np.abs(S[1]).max(),S2herm=herm,S2min=w[abs(w)>=tol].min(),S2neg=w.min(),ker=ker,K=K,nk=nk)
