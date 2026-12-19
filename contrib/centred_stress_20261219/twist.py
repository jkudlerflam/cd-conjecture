"""Compare the single nearly degenerate transition to full qubit spectra."""
from math import pi,sin,cos
import numpy as np
from qubit import I,X,Y,Z,kron,cells,measure


def check(L,N,delta):
    t=pi/L
    x=N*t
    phi=t-delta
    mu=2*cos(t)*cos(x)
    assert 2*cos(phi)*(cos(x)-np.tan(t/2)*sin(x))<mu
    assert 2*cos(phi)*(cos(x)+np.tan(t/2)*sin(x))>mu
    n=(I-Z)/2
    plus=(X+1j*Y)/2
    T=-np.exp(1j*phi)*kron(plus,plus.conj().T)
    h=T+T.conj().T+mu*(kron(n,I)+kron(I,n))/2
    G=cells(L,h)
    E,U=np.linalg.eigh(G.sum(axis=0))
    emin=mu*N-2*cos(phi)*sin(x)/sin(t)
    # Site decomposition drops the scalar mu/2 at each site.
    assert abs(E[0]+mu*L/2-emin)<1.e-10
    gap=4*sin(x)*sin(delta)
    assert abs((E[1]-E[0])-gap)<1.e-11
    def first(C):
        op=np.tensordot(np.exp(2j*x*np.arange(L)),C,axes=1)
        return U[:,1].conj()@(op@U[:,0])
    u=mu-2*cos(x)*cos(delta)
    w=mu*cos(x)-2*cos(delta)
    assert abs(abs(first(G))-abs(u))<1.e-9
    R=measure((E,U),G,N)
    b=u**2/(L*gap**2)
    assert R>=b*(1-1.e-7)
    A=.82*n-.75*X+.66*Y
    raw=cells(L,h+kron(A,I)-kron(I,A),raw=True)
    assert abs(abs(first(raw))**2-w**2-(2*.82*sin(x))**2)<1.e-9
    print(L,N,"delta %.4g gap %.7g site term %.7g full %.7g raw term %.7g"%
          (delta,gap,b,R,w*w/(L*gap**2)))


if __name__=="__main__":
    for L,N in ((4,1),(6,2),(8,3)):
        for delta in (1.e-3,1.e-5):
            check(L,N,delta)
