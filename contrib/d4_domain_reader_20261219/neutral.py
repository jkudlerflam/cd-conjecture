"""Test the realignment bound with complex orthonormal reader encodings."""
import numpy as np


def target(w,g,extra):
    # Rows (output bit, input head), columns (output head, input bit)
    T=np.zeros((6,6),complex)
    for s in range(2):
        for c in range(2):
            T[3*c+s,2*s+c]=-w*(-1)**(c*(1-s))
            T[3*(1-c)+s,2*(1-s)+c]=g if not s else -g*(-1)**c
    T[2::3,4:]=extra
    return T


def factors(E):
    L=np.einsum("bys->bsy",E).reshape(6,2)
    R=np.einsum("xcq->qcx",E).reshape(6,2)
    return L,R


def norm(E,T):
    L,R=factors(E)
    def remove(A):
        return np.eye(6)-A@np.linalg.pinv(A)
    return np.linalg.norm(remove(L)@T@remove(R))


def compare(E,rng):
    L,R=factors(E)
    A=rng.normal(size=(2,2,3))+1j*rng.normal(size=(2,2,3))
    B=rng.normal(size=(3,2,2))+1j*rng.normal(size=(3,2,2))
    M=(np.einsum("bxs,xcq->bsqc",A,E.conj())
       +np.einsum("bys,qyc->bsqc",E,B)).reshape(6,6)
    assert np.max(abs(M-L@B.transpose(1,0,2).reshape(2,6)
                      -A.transpose(0,2,1).reshape(6,2)@R.T.conj()))<1.e-12
    assert np.linalg.matrix_rank(M)<=4


if __name__=="__main__":
    rng=np.random.default_rng(19)
    T=target(3,2,np.zeros((2,2)))
    k=np.sqrt(13)
    assert np.max(abs(np.linalg.svd(T,compute_uv=False)[:4]-k))<1.e-12
    for v in [0.,.25,.5,1.,2.]:
        errs=[]
        for _ in range(500):
            E=np.linalg.qr(rng.normal(size=(4,3))+1j*rng.normal(size=(4,3)))[0]
            E=E.reshape(2,2,3)
            compare(E,rng)
            extra=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
            extra*=v*k/np.linalg.norm(extra)
            err=norm(E,target(3,2,extra))/k
            assert err>=max(1-v,min(1,v))-1.e-12
            errs.append(err)
        print("extra/k",v,"minimum error/k","%.7f"%min(errs))
