"""Check the interacting sector source and inverse against literal spin tensors."""
from ring_measure import R,ground,low,modes,measure,DELTA,FIELDS
from qubit import I,X,Y,Z,kron
import numpy as np


def expand(o,ids,m,v):
    idx,s=np.divmod(o.address,o.L)
    b=np.zeros((len(o.rep),v.shape[1]),complex)
    b[ids]=v/np.sqrt(o.period[ids,None])
    return b[idx]*np.exp(-2j*np.pi*m*s[:,None]/o.L)


def test(L,h):
    o=R.Orbits(L)
    def pair(j,A,B):
        ops=[I]*L
        ops[j]=A
        ops[(j+1)%L]=B
        return kron(*ops[::-1])
    B=np.array([19/32*pair(j,X,Y)+13/32*pair(j,Y,X)+pair(j,Z,Z)
                for j in range(L)])
    F=np.array([-h*pair(j,Z,I) for j in range(L)])
    E,U=np.linalg.eigh((B+F).sum(axis=0))
    E0,labels=ground(o,h)
    assert abs(E0-E[0])<1.e-10
    assert len(labels)==sum(E<E0+1.e-8)
    for p,m in labels:
        b=R.Bonds(o,p,DELTA,h)
        H,ids=b.block(m)
        _,v=low(H,1)
        psi=expand(o,ids,m,v[:,:1])[:,0]
        assert np.linalg.norm((B+F).sum(axis=0)@psi-E0*psi)<1.e-10
        for n in (-3,-2,-1,1,2,3):
            mt=(m-n)%L
            M,out=b.block(mt)
            V=modes(b,ids,v[:,0],mt,out,n,h)
            ph=lambda a:np.exp(2j*np.pi*n*(np.arange(L)+a)/L)
            ref=np.stack([np.tensordot(ph(t),A@psi,axes=1)
                          for t,A in [(.5,B),(0,F)]],axis=1)
            assert np.linalg.norm(expand(o,out,mt,V)-ref)<1.e-10
            _,_,W,_,_=measure(M,E0,V,8)
            keep=E>E0+1.e-8
            full=U[:,keep]@((U[:,keep].conj().T@ref)/(E[keep]-E0)[:,None])
            assert np.linalg.norm(full-expand(o,out,mt,W))<1.e-8
    print(L,h,len(labels),"direct ground blocks and all six sources checked")


def check_solve(L,h):
    o=R.Orbits(L)
    E0,labels=ground(o,h)
    for p,m in labels:
        b=R.Bonds(o,p,DELTA,h)
        H,ids=b.block(m)
        _,v=low(H,1)
        for n in (1,2,3):
            mt=(m-n)%L
            M,out=b.block(mt)
            V=modes(b,ids,v[:,0],mt,out,n,h)
            a=measure(M,E0,V,4)[2]
            t=measure(M,E0,V,20)[2]
            assert np.linalg.norm(a-t)<1.e-8*max(1.,np.linalg.norm(a))
    print(L,h,"sparse solves with 4 and 20 deflated levels agree to 1e-8")


if __name__=="__main__":
    np.random.seed(771)
    for h in FIELDS:
        for L in (7,8,9):
            test(L,h)
        check_solve(14,h)
