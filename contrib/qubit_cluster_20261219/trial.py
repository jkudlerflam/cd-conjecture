"""Geometric trial waves with gap coordinates r,s starting at zero."""
import numpy as np
from scipy.linalg import eigh

def waves(u, radii):
    # psi=exp(iK x_1) z^r w^s, r,s = gaps - 2
    if u>=3.4:
        return -1, np.array([(a,-b) for a,b in radii],dtype=complex)
    t = (-u+1j*np.sqrt(16-u*u))/4
    return t, np.array([(a*x,b*y) for a,b in radii
              for x,y in [(1,t.conjugate()),(1,t),(t*t,t)]])


def matrix(u, radii):
    t,zw=waves(u,radii)
    z,w=zw.T
    iz=z.conj()[:,None]
    iw=w.conj()[:,None]
    rz=iz*z
    rw=iw*w
    g=1/((1-rz)*(1-rw))
    v=sum((1-r)*(-2-2*r/3) for r in (rz,rw))
    for j,k in ((1,u),(2,1)):
        # x1 up, x2 up, x3 up (and reverse)
        for v1 in (t*iz,z*iw,w[None,:]):
            v+=k*(v1**j+v1.conj().T**j)
    assert np.max(np.abs(v-v.conj().T))<1e-10
    return v*g,g


def variational(u, radii):
    h,g=matrix(u,radii)
    d=np.sqrt(np.abs(np.diag(g)))
    gr=g/(d[:,None]*d)
    hr=h/(d[:,None]*d)
    e,M=eigh(gr)
    M=M[:,e>1e-10]/np.sqrt(e[e>1e-10])
    y,V=eigh(M.conj().T@hr@M)
    c=(M@V[:,0])/d
    c/=np.max(np.abs(c))
    return y[0],c
