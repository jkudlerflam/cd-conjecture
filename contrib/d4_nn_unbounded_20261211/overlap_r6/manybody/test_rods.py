import numpy as np, time
from rods import *
# U=0: free fermions, each species N_a=3 on L=8 ring with sign -> periodic for odd N
L=8; sec=Sector(L,(3,3)); H=hamiltonian(sec,1,0.0); w,V=lowest(H,1)
k=2*np.pi*np.arange(L)/L; e=np.sort(-2*np.cos(k)); print('free', w[0], 2*e[:3].sum())
# entanglement of free fermions vs correlation-matrix formula
occ=configs(sec); S=entropies(sec,V[:,0],[1,2,3,4],occ)
def ffS(l,N):
    ks=2*np.pi*np.array([0,1,-1])/L; x=np.arange(l)
    C=sum(np.exp(1j*q*(x[:,None]-x[None,:])) for q in ks)/L
    lam=np.linalg.eigvalsh(C); lam=lam[(lam>1e-12)&(lam<1-1e-12)]
    return -(lam*np.log(lam)+(1-lam)*np.log(1-lam)).sum()
print(S, [2*ffS(l,3) for l in [1,2,3,4]])
# compare with dense ED of a two-site Hubbard for U
sec=Sector(2,(1,1)); print(np.linalg.eigvalsh(hamiltonian(sec,1,4.0).toarray()))
# random bond consistency: n=3 hermitian
sec=Sector(6,(2,1,1)); H=hamiltonian(sec,3,[2.,1.5,0.7]); print('herm',abs(H-H.T).max(), sec.D)
