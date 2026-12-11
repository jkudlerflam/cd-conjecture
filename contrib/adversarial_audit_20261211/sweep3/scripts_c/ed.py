import numpy as np, sys, json, time
from scipy.sparse.linalg import LinearOperator, eigsh
# spin-3/2 basis m=3/2..-3/2
s=1.5; m=np.array([1.5,.5,-.5,-1.5])
Sz=np.diag(m); Sp=np.zeros((4,4))
for i in range(1,4): Sp[i-1,i]=np.sqrt(s*(s+1)-m[i]*(m[i]+1))
Sx=(Sp+Sp.T)/2; Sy=(Sp-Sp.T)/(2j)
SS=(np.kron(Sx,Sx)+np.kron(Sy,Sy)+np.kron(Sz,Sz)).real
# projectors via J(J+1)/2 = SS + 15/4
X=SS; ev={J:(J*(J+1)-7.5)/2 for J in range(4)}
P={}
for J in range(4):
    M=np.eye(16)
    for K in range(4):
        if K!=J: M=M@(X-ev[K]*np.eye(16))/(ev[J]-ev[K])
    P[J]=M
def bond_lam(l): return sum(l[J]*P[J] for J in range(4))
def run(h,L,nev=2):
    hb=h.reshape(4,4,4,4)
    # sector mask: Sz=0 and n(3/2)-n(-3/2) = 0 ... use Sz=0 and Sp4 second Cartan for sp4; for general SU2 just Sz=0
    digs=np.indices([4]*L).reshape(L,-1)
    sz=m[digs].sum(0)
    mask=(np.abs(sz)<1e-9)
    if SP4: 
        q=( (digs==0).astype(int)-(digs==3)).sum(0); mask&=(q==0)
    mask=mask.astype(float)
    N=4**L
    def mv(v):
        v=v.reshape([4]*L); out=np.zeros_like(v)
        for i in range(L):
            j=(i+1)%L
            out+=np.moveaxis(np.tensordot(hb, v, axes=([2,3],[i,j])),[0,1],[i,j])
        return out.reshape(-1)
    A=LinearOperator((N,N),matvec=mv,dtype=float)
    rng=np.random.default_rng(1); v0=rng.standard_normal(N)*mask
    w,V=eigsh(A,k=nev,which='SA',v0=v0,tol=1e-10,ncv=30)
    o=np.argsort(w); w=w[o]; V=V[:,o]
    psi=V[:,0].reshape(4**(L//2),-1)
    sv=np.linalg.svd(psi,compute_uv=False); p=sv**2; p=p[p>1e-14]
    S=-(p*np.log(p)).sum()
    # quarter too
    return w.tolist(), float(S)
SP4=False
if __name__=='__main__':
    tag=sys.argv[1]; L=int(sys.argv[2])
    if tag.startswith('sp4'):
        phi=float(tag[3:])*np.pi; h=-(np.cos(phi)*P[0]+np.sin(phi)*P[2]); SP4=True
    elif tag=='p4top': h=bond_lam([0,-0.382,-0.830,-0.406])
    elif tag=='p4b': h=bond_lam([0,-0.077,-0.945,-0.317])
    elif tag=='su4': h=bond_lam([-1,1,-1,1])
    t=time.time(); w,S=run(h,L)
    print(json.dumps(dict(tag=tag,L=L,E=w,S_half=S,t=time.time()-t)),flush=True)
