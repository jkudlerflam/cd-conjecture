"""Shared flux and joint-error certificates for phase-1.53 and four-term strips."""
from functools import lru_cache
import numpy as np
from flint import arb

from reciprocal import as_ball, exact, projection, sq
from shared_fold import inputs, combined
from all_speeds import curve, bracket
from arm_bounds import curve as with_arms
from cheb import ball_pair
from wick_four import data as shorter
from reference import archived, BRANCHES
from arms import data


@lru_cache(maxsize=2)
def tables(L):
    X = curve(L, False)
    W = with_arms(L)
    assert all((p-q).contains(0) for p,q in zip(X[:,:9].flat,W[:,:9].flat,strict=True))
    hit = ball_pair(L, arb(0), False)
    ca = ball_pair(L, arb(0), True, arms=True)
    return [(X[:,:9],hit[:9]),(W[:,9:],ca[9:]),(X[:,9:],hit[9:])]


def four(key):
    L,(C,H,F) = archived(key)
    arms = np.stack([x.reshape(3,3,4,4).swapaxes(0,1) for x in shorter(key)[:2]])
    return [(y,x,s) for y,(x,s) in zip((C,arms.reshape(18,4,4),H),tables(L),strict=True)], (L,F)


def flux(rows, reciprocal):
    n = len(rows)
    if reciprocal:
        obs, rays = [], []
        for L, y in rows:
            u = as_ball(y)
            w = 1/(n*sq(u)).sqrt()
            obs.append(u*w)
            rays.append(exact(L,True)[2]*w)
        out = (1-projection([None,None,np.concatenate(obs)],
                            [None,None,np.concatenate(rays)])).sqrt()
    else:
        other = np.arange(27).reshape(3,3,3)[::-1].transpose(0,2,1).ravel()
        cost = arb(0)
        for length in sorted(set(L for L,_ in rows)):
            u = [as_ball(y) for L,y in rows if L == length]
            w = [1/sq(z) for z in u]
            m = sum(z*s for z,s in zip(u,w))*(1/sum(w))
            p = (m+m[other].swapaxes(1,2))/2
            cost += sum(sq(z-p)*s for z,s in zip(u,w))
        out = (cost/n).sqrt()
    assert 0 < out < 1
    print("flux",bracket(out,out),flush=True)
    return out


def series(samples, parts=12):
    groups, ff = zip(*samples)
    for recip in (True, False):
        f = flux(ff,recip)
        c,a,h,ca = [combined(groups,g,recip,parts) for g in ((0,),(1,),(2,),(0,1))]
        for name,z,m in (("C",c,1),("CA",ca,2)):
            for use in (False,True):
                bound = [((x*x*m+y*y+use*f*f)/(m+1+use)).sqrt()
                         for x,y in zip(z,h)]
                print(name+"H"+"F"*use,bracket(*bound),flush=True)


def report():
    print("phase-1.53",flush=True)
    series([(inputs(L),(L,data(L)[1][2])) for L in (128,256)])
    all_four = [four(key) for key in BRANCHES]
    for name, subset in (("even",all_four[:2]),("256",all_four[1:]),("all",all_four)):
        print(name,flush=True)
        series(subset)


if __name__ == "__main__":
    report()
