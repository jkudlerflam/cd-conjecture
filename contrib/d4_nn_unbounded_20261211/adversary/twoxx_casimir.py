"""Independent check of numerics calibration row 'two XX legs, v=2,0.6: C1 c_cas = 4.60 (6,10), cv = 2.72'.
Exact free-fermion ring energies (both fermion-parity boundary conditions, minimum over N), no ED."""
import numpy as np
def e0_xx(J,L):
    best=np.inf
    for N in range(L+1):
        # JW: periodic spins -> fermion BC antiperiodic if N even, periodic if N odd
        ks=2*np.pi*(np.arange(L)+(0.5 if N%2==0 else 0))/L
        eps=np.sort(2*J*np.cos(ks))
        best=min(best,eps[:N].sum())
    return best
def E0(L): return e0_xx(1.0,L)+e0_xx(0.3,L)
L1,L2=6,10
cv=6*(E0(L1)/L1-E0(L2)/L2)/(np.pi*(1/L2**2-1/L1**2))
print("cv(6,10)=%.3f  exact sum c v = %.3f ; c_cas with v_min=0.6: %.2f"%(cv,2*1+2*0.3,cv/0.6))
