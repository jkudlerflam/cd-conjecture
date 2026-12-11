"""Calibration: connected-OSR-1 bond with c > 1/2. Quantum spin-1 Blume-Capel chain
h = -Sz(x)Sz + (D(Sz^2) - G Sx) on-site split symmetrically. Along the Ising critical line G_c(D) (odd-gap
crossing L=8/10, PBC), chord c at L=12. Expect 1/2 on the Ising part rising toward 7/10 at the tricritical point."""
import numpy as np, sys
from adv5 import *
from scipy.optimize import brentq
Sz=np.diag([1.,0,-1]); Sx=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2); I=np.eye(3)
def bond(D,G):
    o=D*Sz@Sz-G*Sx
    return -np.kron(Sz,Sz)+0.5*(np.kron(o,I)+np.kron(I,o))
def sgap(D,G,L):
    w,_=ground(build_H(bond(D,G),3,L,pbc=True),k=2); return L*(w[1]-w[0])
for D in [float(x) for x in sys.argv[1:]]:
    f=lambda G: sgap(D,G,8)-sgap(D,G,10)
    Gs=np.linspace(0.05,2.5,50); vals=[f(g) for g in Gs]
    roots=[]
    for a,b,fa,fb in zip(Gs[:-1],Gs[1:],vals[:-1],vals[1:]):
        if fa*fb<0: roots.append(brentq(f,a,b,xtol=1e-6))
    for Gc in roots:
        H=build_H(bond(D,Gc),3,12,pbc=True); w,v=ground(H,k=3)
        S=ent_profile(v[:,0],3,12)
        print(f"D={D:.3f} Gc={Gc:.5f} r={osr(bond(D,Gc),3)[0]} c_chord(L=12,l>=2)={chord_c(S,12,True,lmin=2):.3f} "
              f"gap ratio (E2-E0)/(E1-E0)={(w[2]-w[0])/(w[1]-w[0]):.2f}",flush=True)
