import sys,numpy as np
sys.path.insert(0,'/home/user/cd-conjecture/contrib/d8_chiral_stability_20261211/toy_calibration')
from toy_dmrg import Toy
from tenpy.algorithms.exact_diag import ExactDiag
from tenpy.networks.mps import MPS
L,Np,phi=12,3,0.3
M=Toy(dict(L=L,bc_MPS="finite",bc_x="open",phi=phi,V=0.0))
ED=ExactDiag(M,charge_sector=[Np]); ED.build_full_H_from_mpo(); ED.full_H=ED.full_H; ED.full_diagonalization()
E0=min(ED.E)
h=np.zeros((L,L),complex)
for x in range(L-1): h[x+1,x]+=-1; h[x,x+1]+=-1
for x in range(L-2): h[x,x+2]+=np.exp(-1j*phi); h[x+2,x]+=np.exp(1j*phi)
e=np.linalg.eigvalsh(h); print('ED',E0,'free',e[:Np].sum())
# exact infinite
N=8*200000;k=2*np.pi*np.arange(N)/N
for ph in (0.0,0.05,0.3):
  eps=-2*np.cos(k)+2*np.cos(2*k-ph); print(ph,np.sort(eps)[:N//4].sum()/N)
