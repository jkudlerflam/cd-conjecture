# P1: self-energy spread vs exchange. Own SU(3) t-J ring (hard-core hop -t, J(P-1) on occupied pairs), d=4.
# Species 3 gets on-site energy delta. Find delta_c at which the ground state contains no species-3 object.
import numpy as np, sys
from advtools import *
def bond(J,t=1.):
    h=np.zeros((16,16)); ix=lambda a,b:4*a+b
    for a in (1,2,3):
        h[ix(0,a),ix(a,0)]=h[ix(a,0),ix(0,a)]=-t
        for b in (1,2,3):
            if a!=b: h[ix(b,a),ix(a,b)]+=J; h[ix(a,b),ix(a,b)]-=J
    return h
L=int(sys.argv[1]); N=int(sys.argv[2])
q=[np.array([0,1,0,0]),np.array([0,0,1,0]),np.array([0,0,0,1])]
for J in [0.3,0.1,0.03]:
    E={}
    for n3 in range(0,N//3+1):
        best=1e9
        for n1 in range(0,N-n3+1):
            n2=N-n3-n1
            if n2<n1: continue
            if n3>n2 or n3>n1: continue  # take species 3 the minority (ordering wlog by symmetry of 1,2)
            B=sector_basis(4,L,q,(n1,n2,n3))
            # N odd -> fermion and boson rings agree; use N odd
            w,_=lowest(chain_H(bond(J),4,L,True,B),1); best=min(best,w[0])
        E[n3]=best
    # delta_c: smallest delta such that argmin_{n3} E[n3]+delta*n3 = 0
    dc=max((E[0]-E[k])/k for k in E if k>0)
    print(f"L={L} N={N} J={J} E(n3)={ {k:round(v,4) for k,v in E.items()} } delta_c={dc:.4f} delta_c/J={dc/J:.2f}",flush=True)
