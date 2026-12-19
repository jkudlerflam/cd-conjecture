"""Check vacuum coefficients and perturbation errors on full spin rings."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, spsolve


def matrices(L,u,mu):
    idx = np.arange(2**L)
    a = np.zeros(len(idx))
    w = np.zeros(len(idx))
    trow,tcol,wrow,wcol = [],[],[],[]
    for j in range(L):
        p,q = 1<<j,1<<((j+1)%L)
        a += ((idx&p)!=0)&((idx&q)!=0)
        w -= ((idx&p)!=0)*((mu+6)/2)
        pair = idx[(idx&(p+q))==0]
        hop = idx[(idx&(p+q))==p]
        trow.extend(pair+p+q)
        tcol.extend(pair)
        wrow.extend(hop-p+q)
        wcol.extend(hop)
    def matrix(rows,cols,v):
        return sp.csr_matrix((np.full(len(rows),v),(rows,cols)),shape=(2**L,)*2)
    T = matrix(trow,tcol,1.)
    W = matrix(wrow,wcol,1j*u/2)
    return a,T+T.T,W+W.conj().T+sp.diags(w)


def verify(L,u,mu):
    a,T,W = matrices(L,u,mu)
    v = np.eye(1,2**L)[0]
    p = np.flatnonzero(a==0)
    R = sp.diags(1/np.maximum(1,a)*(a>0))
    t = T@v
    h = T@(R@t)
    c4 = -h@(R@h)+t@(R@W@(R@t))+L*(t@(R@R@t))
    assert abs(c4/L+mu+7/3)<1e-10
    K = 2*(W[p][:,p]-T[p]@R@T[:,p]+L*sp.eye(len(p)))
    source = (2*(T@(R@h)-W@(R@t)))[p]
    two = [i for i,j in enumerate(p) if int(j).bit_count()==2]
    assert np.count_nonzero(abs(source)>1e-10)==L
    assert abs(np.linalg.norm(source[two])**2/L-16/9)<1e-10
    shift = np.vdot(source[two],spsolve(K[two][:,two],source[two]))/L
    scalar = (2*c4/L-shift).real
    print("L", L, "scaled fourth order", round(scalar,10))
    errors = []
    for eps in (.04,.02,.01):
        H = sp.diags(a)+eps*T+eps**2*W
        E = eigsh(H,k=1,which="SA",tol=1e-12,v0=v+1e-3*np.cos(np.arange(len(v))))[0][0]
        err = abs(2*(E/L+eps**2)/eps**2-eps**2*scalar)
        errors.append(err)
    print("absolute errors after rescaling", " ".join("%.7g"%e for e in errors))
    assert all(12<b/a<20 for a,b in zip(errors[1:],errors))
    return scalar


if __name__ == "__main__":
    u,mu = 4.5,-7.25
    lam = (mu+np.sqrt(mu**2-4))/2
    bulk = -2*mu-14/3-16/9/(-2*mu-2/3+2*lam)
    print("bulk coefficient", round(bulk,10))
    for L in (8,12):
        value = verify(L,u,mu)
        assert abs(value-bulk)<(0.02 if L==8 else 0.001)
