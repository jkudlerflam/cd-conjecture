import numpy as np, sys
from scipy.linalg import toeplitz, eigvalsh
T=np.array([[-1.0,-1.227367585451473167858711692666558366775e-3],[-3.667144541114009494561734830722773841673e-4,-8.391371988436130405918292173359355933958e-7]])
u=-5.282721299953968e-15
N=int(sys.argv[1]); ls=[int(a) for a in sys.argv[2].split(',')]
k=2*np.pi*np.arange(N)/N
H=np.exp(1j*k)[:,None,None]*T+np.exp(-1j*k)[:,None,None]*T.T+u*np.eye(2)
w,V=np.linalg.eigh(H); occ=(w<0)
P=np.einsum('kia,ka,kja->kij',V,occ,V.conj()); Cr=np.fft.fft(P,axis=0)/N
prev=None
for l in ls:
    C=np.empty((2*l,2*l),complex)
    r=np.arange(l)
    for a in range(2):
        for b in range(2):
            col=Cr[r,a,b]; row=Cr[(-r)%N,a,b]
            C[a::2,b::2]=toeplitz(col,row)
    C=(C+C.conj().T)/2
    ev=eigvalsh(C,overwrite_a=True,check_finite=False); ev=ev[(ev>1e-15)&(ev<1-1e-15)]
    s=float(-np.sum(ev*np.log(ev)+(1-ev)*np.log(1-ev)))
    x=np.log(N/np.pi*np.sin(np.pi*l/N))
    print(N,l,round(s,6),("local c=%.3f"%(3*(s-prev[1])/(x-prev[0]))) if prev else "",flush=True); prev=(x,s)
