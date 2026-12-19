"""Match the fractional strip coordinates by crossing 128 and 256 endpoint filters."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from ward import load, weight


def resample(n,m,radius):
    """Apply the n-site filters to values measured on the m-site grid."""
    w=weight(n)[2]
    support=np.flatnonzero(weight(m)[2].sum(axis=0))
    first,last=support[0]-3,support[-1]+3
    v=np.zeros((3,m))
    for i in np.flatnonzero(w.sum(axis=0)):
        x=(i+.5)*m/n-.5
        ids=np.arange(2*radius)+int(np.floor(x))-radius+1
        assert ids[0]>=first and ids[-1]<=last
        for j in ids:
            k=ids[ids!=j]
            v[:,j]+=w[:,i]*np.prod((x-k)/(j-k))
    for p in range(2*radius):
        assert np.allclose(v@(((np.arange(m)+.5)/m)**p),w@(((np.arange(n)+.5)/n)**p),
                           rtol=1e-13,atol=2e-16)
    return v


def paired(a,b,radius):
    def both(raw,w):
        return np.einsum("ij,jab->aib",w,raw).reshape(12,12)
    def layouts(u):
        return u.reshape(3,4,3,4).transpose(0,2,1,3).reshape(9,4,4)
    i,j=a[0],b[0]
    assert (i,j)==(128,256)
    an,bn=resample(i,j,radius),resample(j,i,radius)
    small=np.vstack([layouts(both(a[-1],bn[:,::-1])),layouts(both(a[-2],bn).T)])
    big=np.vstack([layouts(both(b[-2],an).T),layouts(both(b[-1],an[:,::-1]))])
    return small,big


def solve(c,d):
    norm=np.linalg.norm(d,axis=(1,2))[:,None,None]
    def residual(delta):
        f=expm(-np.log(2)*delta.reshape(2,2))
        return ((f@c@f.T-d)/norm).ravel()
    fit=least_squares(residual,np.eye(2).ravel(),gtol=1.e-12,ftol=1.e-12,xtol=1.e-12)
    assert fit.success
    mat=fit.x.reshape(2,2)
    return mat,np.linalg.norm(fit.fun)/np.sqrt(len(d)),np.linalg.cond(fit.jac)


def trace_bounds(c,d,tol):
    # Every determinant is multiaffine, so extrema occur at corners.
    signs=np.array(list(product((-1.,1.),repeat=4))).reshape(16,2,2)
    cs,ds=[np.linalg.det(m[:,None,:,:]*(1+tol*signs))*np.sign(np.linalg.det(m))[:,None]
           for m in (c,d)]
    assert np.all(np.sign(np.linalg.det(c))==np.sign(np.linalg.det(d)))
    with np.errstate(divide="ignore"):
        upper=-.5*np.log2(np.maximum(0,ds.min(axis=1))/cs.max(axis=1))
        lower=.5*np.log2(np.maximum(0,cs.min(axis=1))/ds.max(axis=1))
    return max(lower),min(upper)


def tests(a,b):
    for rad in [1,2,3]:
        x,y=paired(a,b,rad)
        for i in (0,2):
            c,d=[v[:,i:i+2,i:i+2] for v in (x,y)]
            tr=-.5*np.log2(np.linalg.det(d)/np.linalg.det(c))
            m,res,cond=solve(c,d)
            print("rad",rad,"block",i,"trace min median max",min(tr),np.median(tr),max(tr),
                  "max cond",max(np.linalg.cond(c)),max(np.linalg.cond(d)))
            print("matrix",m.ravel(),"eigen",np.linalg.eigvals(m),"fit error",res,"cond",cond)
            if rad==3:
                for tol in (.005,.01,.02,.05):
                    print("tolerance",tol,"trace interval",*trace_bounds(c,d,tol))


if __name__=="__main__":
    a,b=[load(Path(f)) for f in sys.argv[1:]]
    tests(a,b)
