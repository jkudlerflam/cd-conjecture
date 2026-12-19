"""Worst-case multiplicative errors for a common strip speed, with free dimensions."""
from pathlib import Path
import sys
import numpy as np
from ward import load, parts, NAMES


def bounds(d, b, eps, limits):
    """For each probe eliminate its own w=v*dimension. Inputs divided by G."""
    assert 0 <= eps < 1 and (b > 0).all() and d.shape == b.shape and d.ndim == 2
    left, right = 0., np.inf
    rows = []
    for x, y in zip(d, b):
        a, z = limits
        low = np.vstack((np.column_stack(((1-eps)/((1+eps)*y),
                                           -(x+eps*abs(x))/((1+eps)*y))), [0, a]))
        high = np.column_stack(((1+eps)/((1-eps)*y), -(x-eps*abs(x))/((1-eps)*y)))
        if z < np.inf:
            high = np.vstack((high, [0,z]))
        rows.append((low,high))
        c, m = (low[:,None,:]-high[None,:,:]).reshape(-1,2).T
        if np.any((m == 0) & (c > 0)):
            return None
        pos, neg = m > 0, m < 0
        if pos.any():
            right = min(right, np.min(-c[pos]/m[pos]))
        if neg.any():
            left = max(left, np.max(-c[neg]/m[neg]))
        if left > right or right <= 0:
            return None
    return left, right, rows


def solution(d, b, limits):
    lo, hi = 0., .999
    assert bounds(d, b, hi, limits) is not None
    for _ in range(46):
        mid = (lo+hi)/2
        if bounds(d,b,mid,limits) is None:
            lo = mid
        else:
            hi = mid
    l, r, rows = bounds(d,b,hi+1e-12,limits)
    v = (l+r)/2 if np.isfinite(r) else l+1
    dims = []
    for lower, upper in rows:
        a,z = max(lower@[1,v]), min(upper@[1,v])
        assert a <= z+1e-12
        dims.append((a+z)/(2*v))
    w = v*np.array(dims)[:,None]
    err = np.max(abs(1-v*d-w*b)/(1+v*abs(d)+w*b))
    assert lo-1e-10 < err < hi+1e-10
    return hi, v, dims


def check():
    rng = np.random.default_rng(1132)
    d = rng.uniform(-.2,.2,(4,27))
    delta = np.array([.85, .24, 4., 1.])
    b = (1/.234-d)/delta[:,None]
    e,v,ds = solution(d,b,(0,np.inf))
    assert e < 1e-10 and abs(v-.234) < 1e-9 and np.allclose(ds,delta,atol=1e-9,rtol=0)
    assert solution(d,b,(1,1))[0] > .3
    # For positive D the unit-dimension answer is sharp on two extreme ratios.
    for _ in range(20):
        d,b = rng.uniform(.1,2,(2,2,27))
        target = np.sqrt((d+b).max()/(d+b).min())
        e = solution(d,b,(1,1))[0]
        assert abs(e-(target-1)/(target+1)) < 1e-11


def cap(d, b, eps):
    if bounds(d,b,eps,(0,np.inf)) is None:
        return np.inf
    lo, hi = 0., 1.
    while bounds(d,b,eps,(0,hi)) is None:
        hi *= 2
        if hi > 1e12:
            raise ValueError("dimension cap exceeds numerical search range")
    for _ in range(46):
        mid = (lo+hi)/2
        if bounds(d,b,eps,(0,mid)) is None:
            lo = mid
        else:
            hi = mid
    return hi


def run(path):
    args = load(path)
    print("rad probes min_dim max_dim discrepancy speed witness_dimensions_in_order")
    for radius in (1,2,3):
        g,d,b,_ = parts(*args,radius)
        for ids in [[0,2], [0,1,2,3]]:
            names = ",".join(NAMES[i] for i in ids)
            x,y = [np.stack([(a[...,i,i]/g[...,i,i]).ravel() for i in ids]) for a in (d,b)]
            for interval in [(1,1),(.8,1.2),(.5,1.5),(0,2),(0,np.inf)]:
                err,v,ds = solution(x,y,interval)
                print(radius,names,*interval,*(f"{val:.7g}" for val in [err,v,*ds]))
            print(radius,names,"minimum cap at eps .05 .10",*(f"{cap(x,y,t):.7g}" for t in (.05,.1)))


if __name__ == "__main__":
    check()
    for name in sys.argv[1:]:
        run(Path(name))
