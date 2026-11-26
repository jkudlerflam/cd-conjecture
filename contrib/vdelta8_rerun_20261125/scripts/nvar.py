"""Total particle-number statistics of a stored right-canonical Z2 MPS: P(N) from G(a)=<exp(i a N)>, and cumulants.
usage: python nvar.py <ckpt.npz> [M]"""
import sys,numpy as np,json
def main(fn,M=64):
    z=np.load(fn); L=len([k for k in z.files if k.startswith('M')]); T=[z['M%d'%j] for j in range(L)]; P=int(z['P'])
    G=np.zeros(M,complex)
    for k in range(M//4+1):
        a=2*np.pi*k/M; E=np.ones((1,1),complex)
        for A in T:
            Dl,_,Dr=A.shape
            X=(E@A.reshape(Dl,2*Dr)).reshape(Dl,2,Dr)
            X[:,1,:]*=np.exp(1j*a)
            E=A.reshape(Dl*2,Dr).conj().T@X.reshape(Dl*2,Dr)
        G[k]=np.trace(E)
    # exp(i pi N) = (-1)^P : G(a+pi) = (-1)^P G(a) ; G(-a)=G(a)^*
    for k in range(M//4+1,M//2+1):  # a in (pi/2, pi] : a = pi - b, G(pi-b) = (-1)^P G(-b) = (-1)^P conj G(b)
        G[k]=(-1)**P*np.conj(G[M//2-k])
    for k in range(M//2+1,M): G[k]=np.conj(G[M-k])
    p=np.real(np.fft.fft(G))/M      # p[N mod M]
    return L,P,p
def stats(L,P,p,Nc):
    M=len(p); Ns=np.arange(Nc-M//2,Nc+M//2); q=p[Ns%M]
    m=(q*Ns).sum(); c2=(q*(Ns-m)**2).sum(); c3=(q*(Ns-m)**3).sum(); c4=(q*(Ns-m)**4).sum()-3*c2**2
    return q.sum(),m,c2,c3,c4,Ns,q
if __name__=='__main__':
    for fn in sys.argv[1:]:
        L,P,p=main(fn)
        Nc=int(round(L*0.2))
        s=stats(L,P,p,Nc); s=stats(L,P,p,int(round(s[1])))
        print(fn,'L=%d P=%d norm=%.6f <N>=%.4f k2=%.4f k2/L=%.5f k3=%.4f k4=%.4f'%(L,P,s[0],s[1],s[2],s[2]/L,s[3],s[4]))
        for N,q in zip(s[5],s[6]):
            if q>1e-5: print('   N=%d p=%.5f'%(N,q))
