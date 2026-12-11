"""des Cloizeaux effective Hamiltonian on P4 from full ED at +-eps; odd part/eps^7 vs Schur h7 entrywise."""
import sys, numpy as np
sys.path.insert(0,'/tmp/audit/sweep6/b')
from core import *
from scipy.linalg import sqrtm
name=sys.argv[1]; L=int(sys.argv[2]); eps_list=[float(x) for x in sys.argv[3].split(',')]
q,js=G[name]; N=7; m=4 if q==1 else 3
H=Hdefault(L,q,N)
for (k,amp,lo,hi,i,o) in js: H[k]=(H[k]+pat(L,amp,lo,hi,i,o)).tocsr()
b=nested(H); P4=b['P4']; n4=len(P4); h7=b['F'][3]; h6=b['F'][2]
Hd=[h.toarray() for h in H]
def heff(e):
    M=sum(e**k*Hd[k] for k in range(N+1)); w,V=np.linalg.eigh(M)
    sel=np.argsort(abs(w))[:n4]; A=V[P4][:,sel]; E=w[sel]
    S=A@A.conj().T; Si=np.linalg.inv(sqrtm(S))
    return Si@A@np.diag(E)@A.conj().T@Si
for eps in eps_list:
    hp=heff(eps); hm=heff(-eps)
    odd=(hp-hm)/2/eps**7; even=(hp+hm)/2/eps**6
    print('eps',eps,' |even-h6| max %.3e   |odd-h7| max %.3e  (|h7| max %.3f)'%(abs(even-h6).max(),abs(odd-h7).max(),abs(h7).max()))
    ix={int(s):i for i,s in enumerate(P4)}
    print('   N=1 hop 0->1: ED %.4f  Schur %.4f ; 0->2: ED %.4f Schur %.4f'%(odd[ix[2],ix[1]].real,h7[ix[2],ix[1]].real,odd[ix[4],ix[1]].real,h7[ix[4],ix[1]].real))
    print('   N2 {0,5}->{6,L-1}: ED even %.4f Schur h6 %.4f'%(even[ix[(1<<6)|(1<<(L-1))],ix[1|32]].real,h6[ix[(1<<6)|(1<<(L-1))],ix[1|32]].real))
