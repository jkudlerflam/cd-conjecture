"""Check the three added current modes against ordinary spin matrices."""
from ring_currents import FIELDS, DELTA, R, sources, ground, low
from ring_test import expand
from qubit import I,X,Y,Z,kron
import numpy as np


def test(L,h):
    def pair(a,b,j,r):
        ops = [I]*L
        ops[j] = a
        ops[(j+r)%L] = b
        return kron(*ops[::-1])
    o = R.Orbits(L)
    E0,labels = ground(o,h)
    for p,m in labels:
        b = R.Bonds(o,p,DELTA,h)
        H,ids = b.block(m)
        e,V = low(H,3)
        assert abs(e[0]-E0)<1.e-9
        psi = expand(o,ids,m,V[:,:1])[:,0]
        local = []
        for j in range(L):
            d = lambda k,r: (pair(X,Y,k,r)-pair(Y,X,k,r))/2
            a = lambda k: (pair(X,X,k,1)+pair(Y,Y,k,1))/2
            E = 19/32*pair(X,Y,j,1)+13/32*pair(Y,X,j,1)+pair(Z,Z,j,1)
            jm = (j-1)%L
            ops = [E,-.5*pair(Z,I,j,1),(d(jm,1)+d(j,1))/2,
                   (a(jm)+a(j))/2,d(jm,2)]
            local.append(np.stack([op@psi for op in ops],axis=1))
        for n in (1,-1,2,-2,3,-3):
            q = 2*np.pi*n/L
            mt = (m-n)%L
            H,out = b.block(mt)
            W = sources(b,ids,V[:,0],mt,out,n,h)
            ref = np.tensordot(np.exp(1j*q*np.arange(L)),local,axes=1)
            ref[:,0] *= np.exp(.5j*q)
            assert np.linalg.norm(ref-expand(o,out,mt,W))<1.e-10
    print(L,h,"five sources and six modes match direct spin matrices to 1e-10")


if __name__=="__main__":
    for L in (8,9):
        for h in FIELDS:
            test(L,h)
