"""chainbound §1 row 'Sum X_j Z_{j+1}, c = 1/2': check the low-level degeneracy (open and ring)."""
import numpy as np
from adv5 import *
X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1])
h=np.kron(X,Z)
for L in (8,10,12):
    for pbc in (False,True):
        H=build_H(h,2,L,pbc=pbc).toarray(); w=np.linalg.eigvalsh(H)
        print(f"L={L} pbc={pbc}: E0={w[0]:.6f}, ground degeneracy={np.sum(np.abs(w-w[0])<1e-9)}, 2^(L/2)={2**(L//2)}")
