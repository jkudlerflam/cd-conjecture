"""Two path resolvent compression with a movable Bell wall. NumPy only."""
import numpy as np
from spectrum import dense


def oracle(n,w,g,m=0):
    eig=[]
    for k in (n-1,n,n+1):
        e,Q=np.linalg.eigh(dense(k,w,g,m))
        eig.append((e,Q))
    gap=eig[0][0][0]+eig[2][0][0]-2*eig[1][0][0]
    return eig,gap


def add_to(n,left):
    # map path(n) x bit to path(n+1)
    out=np.zeros(((n+2)*2**(n+2),(n+1)*2**(n+2)))
    for j in range(n+1):
        for s in (0,1):
            for bits in range(2**n):
                for b in (0,1):
                    i=2*((2*j+s)*2**n+bits)+b
                    data=2*bits+b if left else bits+(b<<n)
                    r=(2*(j+int(left))+s)*2**(n+1)+data
                    out[r,i]=1
    return out


def factors(n,left,eig):
    down,_,up=eig
    P=eig[1][1][:,:2**n]
    gain=add_to(n,left)@np.kron(P,np.eye(2))
    loss=add_to(n-1,left).T@P
    # Output indices are energy row, data column and transferred bit.
    gain=(up[1].T@gain).reshape(-1,2**n,2)
    loss=np.einsum("ij,ibk->jkb",down[1],loss.reshape(-1,2,2**n))
    return gain,loss


def test(n,w,g,m=0):
    eig,gap=oracle(n,w,g,m)
    assert gap>0
    down,base,up=eig
    e=base[0][0]
    d=2**n
    I=np.eye(d)
    ext=dec=scalar=local=single=0.
    for left in (False,True):
        gain=factors(n,left,eig)[0]
        loss=factors(n,not left,eig)[1]
        for tau in (.1,.5,1.):
            A=np.einsum("ijb,i,ikc->jbkc",gain,np.exp(-tau*(up[0]-e)),gain)
            B=np.einsum("ijb,i,ikb->jk",loss,np.exp(-tau*(down[0]-e)),loss)
            A=A.reshape(2*d,2*d)
            ext=max(ext,np.max(abs(A-A.trace()*np.eye(2*d)/(2*d))))
            dec=max(dec,np.max(abs(B-B.trace()*I/d)))
        den=up[0][:,None]+down[0][None,:]-2*e
        for M in (np.array([[0.,1.],[1.j,0.]]),np.array([[1.,.5j],[0.,.75]])):
            W=np.einsum("ijb,bc,klc->ikjl",gain,M,loss,optimize=True).reshape(-1,d*d)
            H=W.T.conj()@(W/den.reshape(-1,1))
            reduced=np.einsum("ijil->jl",H.reshape(d,d,d,d))/d
            err=np.max(abs(H-np.kron(I,reduced)))
            local=max(local,err)
            dev=np.max(abs(reduced-reduced.trace()*I/d))
            if M[0,0]==0:
                scalar=max(scalar,dev)
            else:
                single=max(single,dev)
    print(n,w,g,m,"%.4g"%gap,*("%.2e"%x for x in (ext,dec,local,scalar,single)))
    assert max(ext,dec,scalar,local)<1.e-10


if __name__=="__main__":
    print("n w g m gap extension deletion intercell unitary single")
    for w,g,m in [(2,1,0),(1,1,0),(1,2,1)]:
        for n in range(1,4):
            test(n,w,g,m)
