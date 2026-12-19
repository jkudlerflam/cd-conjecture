"""Statevector contractions at both parities, plus the new filters."""
from itertools import product
import numpy as np
from mixed import Z,MAT,box,windows,compute


def state(m):
    psi=np.zeros(2**m.L,complex)
    for i,s in enumerate(product((0,1),repeat=m.L)):
        v,p=np.ones(1),0
        for j,t in enumerate(s):
            a=m.A[j].get((p,t))
            if a is None:
                v=np.zeros(1)
                break
            v=v@a
            p^=t
        psi[i]=v[0]
    return psi


def local(psi,L,W):
    v=np.zeros((4*len(W)+1,len(psi)),complex)
    v[0]=psi
    def apply(a,k,p):
        z=np.tensordot(MAT[p],a.reshape([2]*L),axes=(1,k))
        return np.moveaxis(z,0,k).ravel()
    def both(i,j,p,q):
        return apply(apply(psi,i,p),j,q)
    for r,w in enumerate(W):
        for j in np.flatnonzero(w):
            b=int(j)-1
            p=both(b,b+2,"X","X")-both(b,b+2,"Y","Y")
            q=both(b,b+2,"X","Y")+both(b,b+2,"Y","X")
            h=sum(both(t,t+1,a,a) for a in "XY" for t in [b,b+1])
            d=both(b,b+2,"X","Y")-both(b,b+2,"Y","X")
            v[4*r+1]+=w[j]*(-1)**b*p/2
            v[4*r+2]+=w[j]*(-1)**b*q/2
            v[4*r+3]+=w[j]*h/4
            v[4*r+4]+=w[j]*d/2
    return v


def test(parity):
    L=16
    m=Z.MPS.random(L,parity,11,np.random.default_rng(9721+parity))
    m.schmidt_form()
    a=np.zeros((2,L))
    b=np.zeros((1,L))
    a[:,1:3]=[[.22,.78],[.64,-.4]]
    b[0,5:7]=.31,.69
    t,err=compute(m,a,b,False)
    psi=state(m)
    def action(A,B):
        return np.array([local(y,L,B) for y in local(psi,L,A)])
    left=action(a,b)
    right=action(a[:,::-1],b[:,::-1])
    ref=np.einsum("abi,dci->abcd",left.conj(),right,optimize=True)
    err=max(err,np.max(abs(t-ref)))
    print("parity",parity,"entries",ref.size,"max_error","%.3e"%err)
    assert err<1.e-12


def response():
    a=box()
    x=np.arange(len(a))-13.5
    assert min(a)>0 and abs(sum(a)-1.)<1.e-14
    for k in range(3):
        assert abs(np.exp(1j*x*5*np.pi/24)@(a*x**k))<1.e-12
    print("rms %.5f"%np.sqrt(a@(x*x)))
    for lo,hi in [(.207,.212),(.20,.22),(.75,.85),(.99,1.)]:
        f=np.linspace(lo,hi,10001)
        print("sampled leakage",lo,hi,"%.4g"%np.max(abs(np.cos(np.outer(f*np.pi,x))@a)))
    for L in (128,256):
        b,c=windows(L)
        expected=[2,6] if L==128 else [2,3,6,7]
        assert np.allclose(np.vstack([b,c])@(np.arange(L)+.5)/L,np.array(expected)/16)


if __name__=="__main__":
    response()
    test(0)
    test(1)
