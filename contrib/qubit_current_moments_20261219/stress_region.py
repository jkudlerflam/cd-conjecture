"""Finite-resolution lower envelope for the two stress moments."""
from pathlib import Path
import sys
import numpy as np
from smoothfit import load, sample


def rows(data, width, far):
    grid, c = data
    L = c.shape[1]
    rs = range(28,57,4) if L==128 else range(32,113,8)
    rs = [r for r in rs if r>=6*(width-1)+8]
    if far:
        rs = rs[len(rs)//2:]
    z = []
    for r in rs:
        for a in np.flatnonzero(grid[:,1]==width):
            _, shape, stress = sample(c[a], *grid[a], r)
            assert (shape[:,0]>0).all() and (shape[:,1]<0).all()
            z.append((stress/shape[:,0], -shape[:,1]/shape[:,0]))
    return np.array(z).transpose(2,1,0)


def constraints(group, j):
    # n x <= a + b eps after eliminating q = B/A separately on each state.
    out = []
    for sector in group:
        y, r = sector[j]
        t = 1/r
        z = y*t
        n = z-np.r_[0,z][:,None]
        a = t-np.r_[0,t][:,None]
        b = np.r_[0,t][:,None]+t
        out.append(np.stack((n,a,b)).reshape(3,-1))
    return np.hstack(out)


def project(planes, eps):
    n, a, b = planes
    rhs = a+b*eps
    if ((n == 0) & (rhs<0)).any():
        return None
    l = max(0.,max(rhs[n<0]/n[n<0],default=-np.inf))
    u = min(rhs[n>0]/n[n>0],default=np.inf)
    if u <= 0 or u < l:
        return None
    return l,u


def lower(planes, eps):
    xx, zz = (project(p,eps) for p in planes)
    if xx is None or zz is None:
        return None
    return zz[0]/xx[1]**2


def threshold(planes, ceiling=np.inf):
    lo, hi = 0., 1.
    for _ in range(50):
        e = (lo+hi)/2
        q = lower(planes,e)
        if q is None or q > ceiling:
            lo = e
        else:
            hi = e
    return hi


def summary(group):
    p = [constraints(group,j) for j in range(2)]
    e = threshold(p)
    ec = threshold(p,1)
    def val(t):
        b = lower(p,t)
        return b if b is not None else np.nan
    return e, ec, val(e+1e-9), *(val(t) for t in (.005,.01,.02,.05))


def test():
    rng = np.random.default_rng(443)
    A = np.array([.1,.008])
    sector = []
    for _ in range(3):
        r = rng.uniform(.5,6,(2,14))
        B = rng.uniform(.1,.4,(2,1))*A[:,None]
        sector.append(np.stack((A[:,None]-r*B,r),axis=1))
    e,ec,c,*_ = summary(sector)
    assert e < 1e-10 < ec and abs(c-1.25) < 1e-7
    for j in range(2):
        p = constraints(sector,j)
        l,u = project(p,.005)
        assert l<1/A[j]<u
        for x in (l,u):
            for a in sector:
                y,r = a[j]
                q = max(0.,max((1-.005-x*y)/r))
                assert max(abs(1-r*q-x*y)) < .005000000001


def run(names):
    data = [load(Path(name)) for name in names]
    L, = {c.shape[1] for _,c in data}
    print("L width subset states min_error C1_threshold C_at_min C_.005 C_.01 C_.02 C_.05")
    for w in sorted(set(data[0][0][:,1])):
        for far in (False,True):
            obs = [rows(a,w,far) for a in data]
            groups = [(str(i),[x]) for i,x in enumerate(obs)]
            if len(obs)>1:
                groups.append(("joint",obs))
            for name, g in groups:
                print(L,w,"far" if far else "all",name,*(f"{x:.7g}" for x in summary(g)))


if __name__=="__main__":
    test()
    run(sys.argv[1:])
