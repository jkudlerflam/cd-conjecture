"""Auditor's own code: microscopic NN chain (default jets) + range-R pattern jets, nested static Schur to order N,
classification by residue labels.  Bit j = site j. Bond convention identical to the repo's (checked in sweep4)."""
import numpy as np
from scipy import sparse

n=np.diag([0.,1.]); I2=np.eye(2); sp=np.array([[0,0],[1,0]],complex); sm=sp.T.copy()
def mybond(v=0,u=0,t=0,p=0,f=0,a=0,b=0):
    h=v*np.kron(n,n)+u/2*(np.kron(n,I2)+np.kron(I2,n))
    z=t*np.kron(sm,sp)+p*np.kron(sp,sp)+f/2*(np.kron(sp,I2)+np.kron(I2,sp))+a*np.kron(n,sp)+b*np.kron(sp,n)
    return (h+z+z.conj().T).astype(complex)
def embed(L,h):
    dim=1<<L; s=np.arange(dim); R=[];C=[];V=[]
    for j in range(L):
        k=(j+1)%L
        loc=2*((s>>j)&1)+((s>>k)&1); rest=s&~((1<<j)|(1<<k))
        for r in range(4):
            for c in range(4):
                if h[r,c]!=0:
                    m=loc==c
                    R.append(rest[m]|((r>>1)<<j)|((r&1)<<k)); C.append(s[m]); V.append(np.full(m.sum(),h[r,c]))
    return sparse.csr_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(dim,dim))
def jets(q):
    u6,t6,c6=(50.,-24.,2.) if q==1 else (332/3,-80.,18.)
    return {0:dict(v=1.),1:dict(a=1.,b=-1.),2:dict(u=2.,t=-1.,p=q),3:{},
            4:dict(u=-(4+4*q+2*q*q),t=2+2*q,s=q*q),5:{},6:dict(u=u6,t=t6,s=-c6)}
def Hdefault(L,q,N):
    J=jets(q); out=[]
    for k in range(N+1):
        d=dict(J.get(k,{})); s=d.pop('s',0)
        M=embed(L,mybond(**d)) if d else sparse.csr_matrix((1<<L,1<<L),dtype=complex)
        out.append((M+s*L*sparse.identity(1<<L,format='csr')).tocsr())
    return out
def pat(L,amp,lo,hi,ins,outs,herm=True):
    """amp*sum_x |outs><ins| on window [x+lo,x+hi] (other window sites empty) (+h.c.)"""
    s=np.arange(1<<L); R=[];C=[]
    for x in range(L):
        mask=sum(1<<((x+j)%L) for j in range(lo,hi+1))
        assert bin(mask).count('1')==hi-lo+1
        ib=sum(1<<((x+j)%L) for j in ins); ob=sum(1<<((x+j)%L) for j in outs)
        sel=(s&mask)==ib; R.append((s[sel]&~mask)|ob); C.append(s[sel])
    M=sparse.csr_matrix((np.full(sum(len(r) for r in R),amp,complex),(np.concatenate(R),np.concatenate(C))),shape=(1<<L,)*2)
    return (M+M.conj().T).tocsr() if herm else M.tocsr()
def schur_series(H,keep,tol=1e-9):
    """H list (dense or sparse), H[0] zero on keep, PD (any block) on rest. Returns S list (same orders) on keep."""
    dim=H[0].shape[0]; rem=np.setdiff1d(np.arange(dim),keep)
    sps=sparse.issparse(H[0])
    def blk(h,r,c):
        if sps: return h[r][:,c].tocsr()
        return h[np.ix_(r,c)]
    A=[blk(h,keep,keep) for h in H]; B=[blk(h,rem,keep) for h in H]; C=[blk(h,rem,rem) for h in H]
    if sps:
        d=np.asarray(H[0].diagonal())[rem].real
        assert abs(C[0]-sparse.diags(C[0].diagonal())).max()<tol and d.min()>tol
        Di=lambda M: sparse.diags(1/d)@M
    else:
        w=np.linalg.eigvalsh(C[0]); assert w.min()>tol, w.min()
        Ci=np.linalg.inv(C[0]); Di=lambda M: Ci@M
    X=[None]; S=[A[0]]
    for nn in range(1,len(H)):
        rhs=B[nn].copy()
        for k in range(1,nn):
            rhs=rhs-C[k]@X[nn-k]
        X.append(Di(rhs))
        s=A[nn].copy()
        for k in range(1,nn):
            s=s-B[k].conj().T@X[nn-k]
        S.append(s)
    return [x.toarray() if sparse.issparse(x) else x for x in S]
def nested(H,tol=1e-9):
    """returns dict P,P2,P4 words, S (orders on P), K (orders 2.. on P2, K[i]=order i+2), F (F[i]=order i+4 on P4)"""
    L=int(round(np.log2(H[0].shape[0])))
    d0=np.asarray(H[0].diagonal()).real
    assert abs(H[0]-sparse.diags(H[0].diagonal())).max()<1e-12
    keep=np.flatnonzero(abs(d0)<tol); P=np.arange(1<<L)[keep]
    S=schur_series(H,keep)
    out=dict(P=P,S=S,S1=abs(S[1]).max())
    k2=np.flatnonzero(abs(S[2]).max(axis=1)<tol)
    K=schur_series(S[2:],k2); out.update(P2=P[k2],K=K,K3=abs(K[1]).max(),S3full=abs(S[3][np.ix_(k2,k2)]).max())
    k4=np.flatnonzero(abs(K[2]).max(axis=1)<tol)
    F=schur_series(K[2:],k4); out.update(P4=P[k2][k4],F=F)
    return out
def occ(x,L): return [j for j in range(L) if x>>j&1]
def label_class(a,b,L,m):
    oa,ob=occ(a,L),occ(b,L)
    if len(oa)!=len(ob): return 'Nchg'
    if a==b: return 'diag'
    ra=sorted(j%m for j in oa); rb=sorted(j%m for j in ob)
    if ra!=rb: return 'Na_chg'
    wa=[j%m for j in oa]; wb=[j%m for j in ob]
    rot=lambda w: min(tuple(w[i:]+w[:i]) for i in range(len(w))) if w else ()
    if rot(wa)!=rot(wb): return 'word_chg'
    return 'conserving_offdiag'
def classify(words,D,L,m,tol=1e-9):
    res={}
    for i,j in zip(*np.nonzero(abs(D)>tol)):
        c=label_class(int(words[i]),int(words[j]),L,m)
        v=abs(D[i,j])
        r=res.setdefault(c,[0,0.]); r[0]+=1; r[1]=max(r[1],v)
    return res
G={'q3':(3,[(3,1.0,-1,4,[0],[-1,1,2,3,4]),(3,1.0,1,6,[1,2,3,4,5],[6])]),
   'q1':(1,[(3,1.0,-3,2,[0],[-3,1,2]),(3,1.0,1,5,[1,2,5],[4])])}
