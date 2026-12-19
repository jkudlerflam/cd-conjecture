"""Common speed and unit total stress charge. Eliminate each strip weight."""
from pathlib import Path
import sys
import numpy as np
from stress_region import rows, load, summary


def planes(group, charge=1.):
    out = []
    for obs in group:
        y = obs[:,0,:]
        t = 1/obs[:,1,:].ravel()
        r = np.zeros((2,2,y.shape[1]))
        r[0,0] = y[0]
        r[1,1] = charge*y[1]
        # Every lower bound on q must be below every upper bound.
        def diff(z):
            return z-np.r_[0,z][:,None]
        lin, quad = r.reshape(2,-1)*t
        total = t+np.r_[0,t][:,None]
        out.append(np.stack([diff(quad),diff(lin),-diff(t),total]).reshape(4,-1))
    return np.hstack(out)


def solve(coeff,eps):
    a,b,c,f = coeff
    d = c-f*eps
    lin = a==0
    if np.any(lin & (b==0) & (d>0)):
        return None
    pos, neg = lin & (b>0),lin & (b<0)
    lo = max(0., np.max(-d[neg]/b[neg],initial=-np.inf))
    hi = np.min(-d[pos]/b[pos],initial=np.inf)
    if lo > hi or hi <= 0:
        return None
    a,b,d = a[~lin],b[~lin],d[~lin]
    det = b*b-4*a*d
    if np.any((det<0)&(a>0)):
        return None
    keep = det>=0
    a,b,d,det = a[keep], b[keep], d[keep], det[keep]
    # Stable quadratic roots, including the double root zero.
    q = -.5*(b+np.copysign(np.sqrt(det),b))
    roots = np.sort(np.stack([q/a, np.divide(d,q,where=q!=0,out=np.zeros_like(q))]),axis=0)
    lo = max(lo,np.max(roots[0,a>0],initial=-np.inf))
    hi = min(hi,np.min(roots[1,a>0],initial=np.inf))
    if lo>hi or hi<=0:
        return None
    # Negative leading coefficients exclude open intervals.
    for start,end in sorted(roots[:,a<0].T.tolist()):
        if start<lo<end or (lo==0 and start==0 and end>0):
            lo=end
        elif start>=lo and end>start:
            hi=min(hi,start)
            break
    if lo>hi or hi<=0:
        return None
    return .5*(lo+hi) if np.isfinite(hi) else lo+1


def threshold(group,charge=1.):
    p = planes(group,charge)
    lo,hi = 0.,1.
    for _ in range(48):
        mid=(lo+hi)/2
        if solve(p,mid) is None:
            lo=mid
        else:
            hi=mid
    x=solve(p,hi+1e-11)
    assert x is not None and x>0
    qs=[]
    for obs in group:
        z = np.array([x,charge*x*x])[:,None]
        y,r = obs[:,0,:],obs[:,1,:]
        q = max(0., np.max((1-hi-1e-11-y*z)/r))
        assert np.max(abs(1-q*r-y*z)) < hi+1e-8
        qs.append(q)
    return hi, 1/np.sqrt(charge*x), *qs


def test():
    rng=np.random.default_rng(117)
    for charge in (1.,1.5,2.):
        for _ in range(10):
            speed=rng.uniform(.12,.4)
            u=charge*speed**np.array([2.,4.])[:,None]
            h=rng.uniform(.1,.5,2)
            group=[]
            for q in h:
                r=rng.uniform(.1,9,(2,12))
                y=u*(1-q*r)
                group.append(np.stack((y,r),axis=1))
            e,v,*qs=threshold(group,charge)
            assert e < 1e-10 and abs(speed-v)<1e-9
            np.testing.assert_allclose(qs,h,rtol=0,atol=1e-9)
            assert threshold(group,charge*1.2)[0]>.001


def run(names):
    data = [load(Path(name)) for name in names]
    L, = {c.shape[1] for _,c in data}
    print("L width subset states min_err cauchy1 unit_common_err speed strip_weights")
    for w in sorted(set(data[0][0][:,1])):
        for far in (False,True):
            obs = [rows(a,w,far) for a in data]
            groups = [(str(i),[x]) for i,x in enumerate(obs)]
            if len(obs)>1:
                groups.append(("joint",obs))
            for name,g in groups:
                e,ec,*_ = summary(g)
                res = threshold(g)
                assert res[0] >= ec-1e-9
                print(L,w,"far" if far else "all",name,*(f"{x:.7g}" for x in (e,ec,*res)))


if __name__=="__main__":
    test()
    run(sys.argv[1:])
