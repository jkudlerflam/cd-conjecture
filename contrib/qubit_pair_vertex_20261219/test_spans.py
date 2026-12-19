"""Compare all four-window contractions with dense six-site operators."""
from functools import reduce
import numpy as np
from mixed import Z, MAT, compute, windows
from spans import sweep


def dense(m,start,W):
    A=np.eye(sum(m.D[start]))[None,:,:]
    def sel(j,p):
        return slice(sum(m.D[j][:p]),sum(m.D[j][:p+1]))
    for i in range(start,start+6):
        B=np.zeros((2,sum(m.D[i]),sum(m.D[i+1])),complex)
        for (p,s),v in m.A[i].items():
            B[s,sel(i,p),sel(i+1,p^s)]=v
        x=np.einsum("ali,bir->ablr",A,B)
        A=x.reshape(-1,*x.shape[-2:])
    O=np.zeros((4*len(W)+1,64,64),complex)
    O[0]=np.eye(64)
    for j,row in enumerate(W):
        for c in np.flatnonzero(row):
            for d,b in [(2,c-1),(3,c-2),(3,c-1)]:
                pauli=[MAT["I"]]*6
                pauli[b-start]=pauli[b+d-start]=(MAT["X"]+1j*MAT["Y"])/2
                P=(-1)**int(b)*reduce(np.kron,pauli)
                B=P+P.conj().T
                K=-1j*(P-P.conj().T)
                if d==2:
                    O[4*j+1]+=row[c]*B
                    O[4*j+2]+=row[c]*K
                else:
                    O[4*j+3]+=row[c]*K/2
                    O[4*j+4]+=row[c]*B/2
    E=np.einsum("ali,zab,bhj->zlhij",A.conj(),O,A,optimize=True)
    return E.reshape(len(O),A.shape[1]**2,A.shape[2]**2)


def test(p):
    m=Z.MPS.random(24,p,8,np.random.default_rng(101629+p))
    m.schmidt_form()
    a,b=np.zeros((2,24)),np.zeros((2,24))
    a[:,2:4]=[[.27,.73],[.5,-.25]]
    b[:,8:10]=[[.63,.37],[.75,-.88]]
    t,err=compute(m,a,b,False,sweep,2)
    op=[dense(m,6*j,W) for j,W in enumerate((a,b,b[:,::-1],a[:,::-1]))]
    ref=np.einsum("aij,bjk,ckl,dlm->abcd",*op,optimize=True)
    err=max(err,np.max(abs(t-ref)))
    print(p,ref.size,"error < 1e-12")
    assert err<1.e-12


if __name__=="__main__":
    for L in (128,256):
        o,i=windows(L)
        a,b=[np.flatnonzero(np.any(x,axis=0)) for x in (o,i)]
        assert 0<=a[0]-2 and a[-1]+2<b[0]-2 and b[-1]+2<L//2
    for p in (0,1):
        test(p)
