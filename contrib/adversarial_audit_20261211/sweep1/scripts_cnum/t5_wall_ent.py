# independent free-fermion entanglement for wall_n2 (2 orbitals per cell), float64 projectors
import numpy as np, sys, time
T=np.array([[-1.0,-1.227367585451473167858711692666558366775e-3],[-3.667144541114009494561734830722773841673e-4,-8.391371988436130405918292173359355933958e-7]])
u=-5.282721299953968e-15
def Cr_of(N):
    k=2*np.pi*np.arange(N)/N
    H=np.exp(1j*k)[:,None,None]*T+np.exp(-1j*k)[:,None,None]*T.T+u*np.eye(2)
    w,V=np.linalg.eigh(H)
    occ=(w<0)
    P=np.einsum('kia,ka,kja->kij',V,occ,V.conj())
    return np.fft.fft(P,axis=0)/N
def S(Cr,l):
    N=Cr.shape[0]; idx=np.arange(l); R=(idx[:,None]-idx[None,:])%N
    C=Cr[R].transpose(0,2,1,3).reshape(2*l,2*l); C=(C+C.conj().T)/2
    w=np.linalg.eigvalsh(C); w=w[(w>1e-15)&(w<1-1e-15)]
    return float(-np.sum(w*np.log(w)+(1-w)*np.log(1-w)))
N=int(sys.argv[1]); ls=[int(a) for a in sys.argv[2].split(',')]
Cr=Cr_of(N)
prev=None
for l in ls:
    s=S(Cr,l)
    x=np.log(N/np.pi*np.sin(np.pi*l/N))
    if prev: print(N,l,round(s,6),"local c=3dS/dchord",round(3*(s-prev[1])/(x-prev[0]),3),flush=True)
    else: print(N,l,round(s,6),flush=True)
    prev=(x,s)
