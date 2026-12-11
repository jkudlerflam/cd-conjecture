"""Check candidates/r2_qubit_residue_zigzag.bond (used as data only) against my own literal one-site-invariant
range-3 qubit ring built from the docstring formula:
  H = sum_j [ P(j,j+2) + r^6 (tau hop(j,j+1) - mu n_j + W n_j n_{j+1}) ],  psi = q r^2|00> - r|01> + r|10> + |11>.
Also period-2 variant (tau,W only on even j). Compare full spectra on n=2L qubits vs blocked d=4 ring of L sites."""
import numpy as np, sys
sys.path.insert(0,'.'); sys.path.insert(0,'../../candidates')
from ringed import ring_from_local
import r2_qubit_residue_zigzag as Z
def myH(n,m,r,tau,mu,W,variant):
    q=np.tan(np.pi/m)**2; psi=np.array([q*r*r,-r,r,1.]); P=np.outer(psi,psi)
    I2=np.eye(2); Pm=np.einsum('ab,cd->acbd',P.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4).reshape(2,2,2,2),np.eye(2).reshape(2,2)) if False else None
    # P on (j,j+2) as a 3-qubit term with identity in middle
    P3=np.zeros((8,8))
    for a in range(2):
     for b in range(2):
      for c in range(2):
       for a2 in range(2):
        for c2 in range(2):
         P3[a*4+b*2+c,a2*4+b*2+c2]+=P[a*2+c,a2*2+c2]
    sp_=np.array([[0,0],[1,0.]]); hop=np.kron(sp_,sp_.T)+np.kron(sp_.T,sp_); nn=np.diag([0,0,0,1.]); N1=np.diag([0,1.])
    e6=r**6
    H=ring_from_local(P3,2,n,3)
    H=H+ring_from_local(-mu*e6*N1,2,n,1)
    if variant=='onesite':
        H=H+ring_from_local(e6*(tau*hop+W*nn),2,n,2)
    else:
        # only even j bonds: build explicitly
        import scipy.sparse as sp
        dim=2**n; idx=np.arange(dim)
        for j in range(0,n,2):
            loc=np.zeros((4,4)); loc=e6*(tau*hop+W*nn)
            # embed via permutation trick: use ring_from_local on single position by masking -> do brute force
            M=sp.kron(sp.kron(sp.identity(2**j),sp.csr_matrix(loc)),sp.identity(2**(n-j-2)))
            H=H+M
    return H
for variant in ('onesite','period2'):
  for kw in (dict(m=4,r=0.3,tau=1.3,mu=0.5,W=0.0),dict(m=3,r=0.2,tau=0.7,mu=-0.3,W=1.1)):
    L=5; n=2*L
    e1=np.linalg.eigvalsh(myH(n,variant=variant,**kw).toarray())
    b=Z.bond(variant=variant,**kw)
    e2=np.linalg.eigvalsh(ring_from_local(b,4,L,2).toarray())
    print(variant,kw,'max spectral diff',np.abs(e1-e2).max(), 'herm',np.abs(b-b.T.conj()).max())
