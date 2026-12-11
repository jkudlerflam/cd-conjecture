"""Attack on nogo C2 parameter counts (39 for U(1) q=(0,1,2,3), 31 for U(1)xU(1)).
Count: real dim of NN bonds commuting with Q=q(x)1+1(x)q, minus constant, telescoping B(x)1-1(x)B (B commuting
with q), scale; then minus the gauge orbit of on-site unitaries u(x)u commuting with q (spectrum-preserving).
Gauge orbit dimension computed numerically at a random bond, modulo telescoping+constant."""
import numpy as np, itertools
rng=np.random.default_rng(0)
def herm_basis(mask):
    B=[]
    idx=np.argwhere(mask)
    for i,j in idx:
        if i<j:
            M=np.zeros((16,16),complex);M[i,j]=M[j,i]=1;B.append(M)
            M=np.zeros((16,16),complex);M[i,j]=1j;M[j,i]=-1j;B.append(M)
        elif i==j:
            M=np.zeros((16,16),complex);M[i,i]=1;B.append(M)
    return B
def vec(M): return np.r_[M.real.ravel(),M.imag.ravel()]
def count(qs):
    Q=[np.kron(np.diag(q),np.eye(4))+np.kron(np.eye(4),np.diag(q)) for q in qs]
    mask=np.ones((16,16),bool)
    for Qm in Q:
        d=np.diag(Qm); mask&=(d[:,None]==d[None,:])
    basis=herm_basis(mask); dim=len(basis)
    # on-site Hermitian generators commuting with all q
    m1=np.ones((4,4),bool)
    for q in qs: q=np.array(q); m1&=(q[:,None]==q[None,:])
    g1=[]
    for i,j in np.argwhere(m1):
        if i<j:
            M=np.zeros((4,4),complex);M[i,j]=M[j,i]=1;g1.append(M)
            M=np.zeros((4,4),complex);M[i,j]=1j;M[j,i]=-1j;g1.append(M)
        elif i==j:
            M=np.zeros((4,4),complex);M[i,i]=1;g1.append(M)
    tele=[np.kron(B,np.eye(4))-np.kron(np.eye(4),B) for B in g1]+[np.eye(16)]
    T=np.array([vec(t) for t in tele]); rT=np.linalg.matrix_rank(T)
    h=sum(rng.normal()*b for b in basis)
    gauge=[1j*(np.kron(G,np.eye(4))+np.kron(np.eye(4),G))@h-1j*h@(np.kron(G,np.eye(4))+np.kron(np.eye(4),G)) for G in g1]
    Gm=np.array([vec(t) for t in tele+gauge]); rG=np.linalg.matrix_rank(Gm,tol=1e-9)
    return dim, dim-rT-1, dim-rG-1
print("U(1) q=(0,1,2,3): commutant, normalised, normalised mod gauge:",count([(0,1,2,3)]))
print("U(1)xU(1):",count([(0,1,0,1),(0,0,1,1)]))
