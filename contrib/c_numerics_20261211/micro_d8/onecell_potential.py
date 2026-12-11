"""One-cell ED (P 0 b0 b1 0 P, one fermion): intra-cell orbital potential E(b0)-E(b1) and hopping in units of lambda^2 g^2.
Shows the single-wall (Q-assisted) term ~ lambda g^2/U^2 that the theorem bounds by O(lambda/U)."""
import sys; sys.path.insert(0,'.')
import numpy as np, warnings; warnings.filterwarnings("ignore")
from ed_two_cells import sector_hamiltonian, code_index
for U in (20.,200.,2000.):
  for lam in (0.001,0.003,0.01):
    for g in (0.1,0.03):
      p=dict(n=2,a=0.75,D=2.0,w=0.3,g=g,lam=lam,U=U)
      H,sec,letters,shape=sector_hamiltonian(p,1,2)
      e,v=np.linalg.eigh(H.toarray())
      c0=code_index(sec,letters,shape,["P","0","1","0","0","P"]); c1=code_index(sec,letters,shape,["P","0","0","1","0","P"])
      O=v[[c0,c1],:2]; S=O@O.T; w_,U_=np.linalg.eigh(S); Si=U_@np.diag(w_**-.5)@U_.T; Hf=Si@O@np.diag(e[:2])@O.T@Si
      sc=lam**2*g**2
      print("U=%g lam=%g g=%g  (E0-E1)/l2g2=%.4f  hop/l2g2=%.4f"%(U,lam,g,(Hf[0,0]-Hf[1,1])/sc,Hf[0,1]/sc))
