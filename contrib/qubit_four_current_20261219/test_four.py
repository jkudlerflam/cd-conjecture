"""Compare every one- through four-window moment to direct statevector actions."""
from itertools import product
import numpy as np
from four import Z,MAT,compute,filters
from ops import O


def statevector(m):
    psi=np.zeros(2**m.L,complex)
    for i,word in enumerate(product((0,1),repeat=m.L)):
        row=np.ones(1)
        sector=0
        for j,s in enumerate(word):
            A=m.A[j].get((sector,s))
            if A is None:
                row=np.zeros(1)
                break
            row=row@A
            sector^=s
        psi[i]=row[0]
    return psi


def local(psi,L,W):
    out=[psi]
    for w in W:
        for op in O:
            v=np.zeros_like(psi)
            for i in np.flatnonzero(w):
                for s,c in op.items():
                    z=psi.reshape([2]*L)
                    for j,p in enumerate(s):
                        if p!="I":
                            k=i+j-2
                            z=np.moveaxis(np.tensordot(MAT[p],z,axes=(1,k)),0,k)
                    v+=c*w[i]*z.ravel()
            out.append(v)
    return np.array(out)


def half(psi,L,outer,inner):
    a=local(psi,L,outer)
    mu=a[1:]@psi.conj()
    a[1:]-=np.outer(mu,psi)
    b=np.array([local(v,L,inner) for v in a])
    nu=b[0,1:]@psi.conj()
    b[:,1:]-=nu[None,:,None]*a[:,None,:]
    return b,mu,nu


def test(parity):
    L=14
    m=Z.MPS.random(L,parity,15,np.random.default_rng(198+parity))
    m.schmidt_form()
    a=np.zeros((2,L))
    b=np.zeros((1,L))
    a[:,1]=1.,-.6
    b[0,4:6]=.31,.69
    t,means,err=compute(m,a,b,False)
    psi=statevector(m)
    left,x,y=half(psi,L,a,b)
    right,v,u=half(psi,L,a[:,::-1],b[:,::-1])
    ref=np.einsum("abi,dci->abcd",left.conj(),right,optimize=True)
    err=max(err,np.max(abs(t-ref)),*(np.max(abs(r-s)) for r,s in zip(means,(x,y,u,v))))
    print("parity",parity,"columns",ref.size,"maximum error","%.3e"%err)
    assert err<1.e-12


if __name__=="__main__":
    for L in (128,256):
        a,b=filters(L)
        f=np.arange(L)+.5
        assert np.max(abs(np.vstack([a,b])@f/L-np.array([4,6,12,13])/32))<1.e-12
    test(0)
    test(1)
