"""Check all 64 data states of a three-cell ring and the heat profiles at n=2,4,6."""
from itertools import product
import numpy as np
from junction import value,joint,X,Y,I,both
from spectrum import dense


def alphabet(n):
    d=1<<n
    Q=np.diag([(-1)**i.bit_count() for i in range(d)])
    A=np.zeros((n,d,d))
    for j in range(n):
        for i in range(d):
            A[j,i^(1<<j),i]=(-1)**(i%(1<<j)).bit_count()
    return d,Q,A


def orbital(n,g,m):
    d,Q,A=alphabet(n)
    H=dense(n,1,g,m)
    x,U=np.linalg.eigh(H)
    assert np.ptp(x[:d])<1.e-10 and x[d]-x[0]>1.e-6
    V=U[:d,:d].copy()
    U[:,:d]=U[:,:d]@V.T/np.sqrt(np.sum(V**2)/d)
    assert np.max(abs(U.T@U-np.eye(len(U))))<1.e-9
    return x-x[0],U


def profiles(n,g,m,details=False):
    d,Q,A=alphabet(n)
    x,U=orbital(n,g,m)
    E=np.unique(x[d:].round(10))
    err=0.
    result=[]
    for j,S,ops in [(0,Y,1j*A),(n,X,A@Q)]:
        sl=slice(2*j*d,2*(j+1)*d)
        G=U[sl,:d]
        turn=both(S,np.eye(d))
        err=max(err,np.max(abs(G.T@turn@G)))
        out=[]
        for h in E:
            W=U[sl,:][:,x.round(10)==h]
            M=G.T@W@W.T@turn@G
            f=np.einsum("ab,iab->i",M,ops.conj()).real/d
            err=max(err,np.max(abs(f@ops.reshape(n,-1)-M.ravel())))
            out.append(f)
        result.append(np.array(out))
    l,r=result
    kernel=1/(E[:,None]+E[None,:])
    B=r.T@kernel@l
    G=l.T@kernel@l
    O=np.linalg.lstsq(l,r,rcond=None)[0].T
    err=max(err,np.max(abs(O-O.T)),np.max(abs(O@O-np.eye(n))),
            np.max(abs(r-l@O.T)),np.max(abs(B-O@G)))
    if details:
        return B
    print(n,g,m,"%.3g %.5g %.5g"%(err,np.linalg.eigvalsh(G)[0],
                                  np.linalg.svd(B-B.T,compute_uv=False)[-1]))
    assert err<1.e-7


def endpoints(n,U):
    d=1<<n
    def proj(j,s,op):
        if not s:
            return np.eye(len(U))-proj(j,1,op)-proj(j,-1,op)
        V=U[2*j*d:2*(j+1)*d,:]
        return V.T.conj()@both((I+s*op)/2,np.eye(d))@V
    return [(proj(n,a,X)[:,:d],proj(0,b,Y)[:,:d],-float(value(a,b)))
            for a,b in product((0,1,-1),repeat=2)]


def cyclic(W):
    q=W.reshape([round(W.shape[0]**(1/3))]*3+[round(W.shape[1]**(1/3))]*3)
    return sum(q.transpose(*[(j-i)%3 for j in range(3)],
                           *[3+(j-i)%3 for j in range(3)]) for i in range(3)).reshape(W.shape)


def spread(A):
    return np.max(abs(A-np.eye(len(A))*np.trace(A)/len(A)))


def ring(g,m):
    n=2
    d,Q,A=alphabet(n)
    x,U=orbital(n,g,m)
    x[:d]=0.
    J=sum(c*both(l,r) for l,r,c in endpoints(n,U))
    J=cyclic(both(J,np.eye(len(U),d)))
    gaps=(x[:,None,None]+x[None,:,None]+x[None,None,:]).ravel()
    err1=spread(J[gaps==0])
    W=J[gaps>0]
    eff=-W.T.conj()@(W/gaps[gaps>0,None])
    B=profiles(n,g,m,True)
    D=joint()
    det=float(D[0,0]*D[1,1]-D[0,1]*D[1,0])
    term=-2*det*sum(B[i,j]*both(A[i]@Q,1j*A[j],np.eye(d))
                    for i,j in product(range(n),repeat=2))
    pred=cyclic(term)
    err2=spread(eff-pred)
    print("ring",g,m,"first %.4g second %.4g signal %.5g"%(err1,err2,spread(pred)))
    assert max(err1,err2)<1.e-12 and err2<1.e-6*spread(pred)


if __name__=="__main__":
    print("n g m max_error min_G min_skew_singular")
    for n in (2,4,6):
        for g,m in [(.3,-.25),(.75,-1.)]:
            profiles(n,g,m)
            if n==2:
                ring(g,m)
