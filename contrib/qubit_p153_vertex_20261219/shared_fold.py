"""Require the same folded overlaps and speed distribution at both lengths."""
import numpy as np
from flint import arb

from all_speeds import check, bracket, curve
from arm_bounds import curve as with_arms
from arms import data
from reciprocal import as_ball, sq
from cheb import ball_pair


def normalize(y, d, count):
    Y = as_ball(y)
    factor = 1/(sq(Y)*count).sqrt()
    return Y*factor,d*factor


def inputs(L):
    a, rows = data(L)
    X = curve(L, True)
    W = with_arms(L)
    assert all((p-q).contains(0) for p,q in zip(X[:,:9].flat,W[:,:9].flat,strict=True))
    hit = ball_pair(L, arb(0), True)
    ca = ball_pair(L, arb(0), True, arms=True)
    return [(rows[0],X[:,:9],hit[:9]),(a.reshape(18,4,4),W[:,9:],ca[9:]),
            (rows[1],X[:,9:],hit[9:])]


def combined(cache, groups, reciprocal, parts):
    obs, ops = [], []
    for triples in cache:
        for i in groups:
            y,x,s = triples[i]
            if reciprocal:
                x = np.broadcast_to(s,x.shape).copy()
            Y,D = normalize(y,x,len(groups)*len(cache))
            obs.append(Y)
            ops.append(D)
    Y,X = np.concatenate(obs),np.concatenate(ops,axis=1)
    assert sq(Y).contains(1)
    lo, hi = check(Y,X,3,1 if reciprocal else parts)
    assert 0 < lo < hi
    print(('reciprocal' if reciprocal else 'arbitrary'),groups,bracket(lo,hi),flush=True)
    return lo,hi


def report(parts=12):
    cache=[inputs(L) for L in (128,256)]
    for recip in (True,False):
        values=[combined(cache,groups,recip,parts) for groups in ((0,), (1,), (2,), (0,1))]
        for i in (0,3):
            lo,hi=[((a*a*(1+(i==3))+b*b)/(2+(i==3))).sqrt()
                   for a,b in zip(values[i],values[2])]
            print('with energy',i,bracket(lo,hi),flush=True)


if __name__ == "__main__":
    report()
