import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, sys
S=1.5; d=4
m=np.arange(S,-S-1,-1)
Sz=np.diag(m); Sp=np.zeros((d,d))
for i in range(1,d): Sp[i-1,i]=np.sqrt(S*(S+1)-m[i]*(m[i]+1))
Sm=Sp.T; I=np.eye(d)
X=np.kron(Sz,Sz)+0.5*(np.kron(Sp,Sm)+np.kron(Sm,Sp))
XJ={J:(J*(J+1)-2*S*(S+1))/2 for J in range(4)}
def Pi(J):
    P=np.eye(16)
    for K in XJ:
        if K!=J: P=P@(X-XJ[K]*np.eye(16))/(XJ[J]-XJ[K])
    return P
Pis={J:Pi(J) for J in range(4)}
assert np.allclose(sum(Pis.values()),np.eye(16))
swap=np.zeros((16,16))
for a in range(4):
  for b in range(4): swap[b*4+a,a*4+b]=1
assert np.allclose(swap,sum((-1)**(3-J)*Pis[J] for J in range(4)))
def ham(h,L):
    D=d**L; H=sp.csr_matrix((D,D))
    hs=sp.csr_matrix(h)
    for i in range(L-1):
        H=H+sp.kron(sp.kron(sp.identity(d**i),hs),sp.identity(d**(L-i-2)))
    # wrap bond (L-1,0): permute
    idx=np.arange(D).reshape([d]*L)
    perm=np.moveaxis(idx,0,-1).reshape(-1)  # rotate
    Pm=sp.csr_matrix((np.ones(D),(np.arange(D),perm)),shape=(D,D))
    B=sp.kron(sp.kron(sp.identity(d**(L-2)),hs),sp.identity(1))
    # bond on sites L-2,L-1 conj by rotation maps to (L-1,0)
    H=H+Pm.T@B@Pm
    return H.tocsr()
def ent(psi,L,l):
    s=np.linalg.svd(psi.reshape(d**l,-1),compute_uv=False)**2; s=s[s>1e-14]
    return -np.sum(s*np.log(s))
L=int(sys.argv[1])
for r in [float(x) for x in sys.argv[2:]]:
    h=-(r*Pis[0]+Pis[2])
    H=ham(h,L)
    w,v=sla.eigsh(H,k=3,which='SA')
    o=np.argsort(w); w=w[o]; psi=v[:,o[0]]
    ells=np.arange(1,L//2+1); Se=np.array([ent(psi,L,l) for l in ells])
    x=np.log(L/np.pi*np.sin(np.pi*ells/L)); sel=ells>=2
    c=3*np.polyfit(x[sel],Se[sel],1)[0]
    print(r,w.round(6),'c_chord',round(c,3))
