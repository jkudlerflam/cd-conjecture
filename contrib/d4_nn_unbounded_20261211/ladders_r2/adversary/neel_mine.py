"""Q3: Neel attempt H'' = sum_j [ n_{j+1} P(j,j+2) + (1-n_{j+1}) Pt(j,j+2) ], Pt = (X x X) P (X x X), on n qubits (ring),
vs period-2 twisted ladder H' = sum_{j even} P(j,j+2) + sum_{j odd} Pt(j,j+2). m=4 (q=1). Own construction."""
import numpy as np, sys; sys.path.insert(0,'.')
from ringed import ring_from_local
from scipy.sparse.linalg import eigsh
import scipy.sparse as sp
def mats(r,m=4):
    q=np.tan(np.pi/m)**2; psi=np.array([q*r*r,-r,r,1.]); P=np.outer(psi,psi)
    X=np.array([[0,1],[1,0.]]); XX=np.kron(X,X); Pt=XX@P@XX
    def three(M,mid):  # M on (0,2), projector on middle qubit value mid
        T=np.zeros((8,8))
        for a in range(2):
         for c in range(2):
          for a2 in range(2):
           for c2 in range(2):
            T[a*4+mid*2+c,a2*4+mid*2+c2]+=M[a*2+c,a2*2+c2]
        return T
    return P,Pt,three
n=12
for r in (0.1,0.05):
    P,Pt,three=mats(r)
    h=three(P,1)+three(Pt,0)
    H2=ring_from_local(h,2,n,3).real
    e2=np.sort(eigsh(H2,k=60,which='SA',tol=1e-12)[0]) if False else np.linalg.eigvalsh(H2.toarray())
    # period-2: P on even j, Pt on odd j
    Hp=sp.csr_matrix((2**n,2**n))
    for j in range(n):
        M=three(P,0)+three(P,1) if j%2==0 else three(Pt,0)+three(Pt,1)
        # embed range-3 op at j on ring via ring_from_local on a single position: build by permutation
        Hj=ring_from_local(M,2,n,3)  # sum over all i; isolate by subtracting? -> do brute force instead
        break
    print(f'r={r}: Hpp zero modes(<1e-12)={np.sum(np.abs(e2)<1e-12)}, levels below r^2: {np.sum(e2<r*r)}, lowest 6: {e2[:6]}, spread of lowest 6 = {e2[5]-e2[0]:.2e}, r^4={r**4:.1e}, r^6={r**6:.1e}',flush=True)
