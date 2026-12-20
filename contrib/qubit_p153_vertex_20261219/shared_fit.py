"""Fit small shared strip models and check all orientations by direct evaluation."""
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np
from numpy.linalg import norm
from numpy.polynomial.chebyshev import chebder, chebvander
from arms import data, factors, predict as middle
from folded import pair
from reference import archived, BRANCHES
from solve import Fit, DEG, RANGE, decoded
from validate_solution import predict
from wick_four import data as shorter


@lru_cache(maxsize=None)
def samples(key):
    if isinstance(key, int):
        arm, (c,h,f) = data(key)
        return key, True, (c,arm.reshape(18,4,4),h,f)
    L,(c,h,f) = archived(key)
    a = np.stack([x.reshape(3,3,4,4).swapaxes(0,1) for x in shorter(key)[:2]])
    return L, False, (c,a.reshape(18,4,4),h,f)


@lru_cache(maxsize=None)
def interpolation(L, average):
    u = np.pi*(np.arange(DEG+1)+.5)/(DEG+1)
    V = np.cos(np.arange(DEG+1)[:, None]*u)
    V *= 2/(DEG+1)
    V[0] /= 2
    def rows(x):
        c,h,f = pair(L,x,average)
        a = factors(L,np.exp([x/2,-x/2])).reshape(18,2,2)
        return np.concatenate([c,a,h,f]).ravel()
    y = V@np.stack([rows(x) for x in RANGE*np.cos(u)])
    return y, chebder(y,axis=0)/RANGE


class Shared(Fit):
    def __init__(self, keys, lists, n, variant):
        self.keys, self.lists = keys, lists
        L, average, (c,_,h,f) = samples(keys[0])
        self.base = Fit(L,(c,h,f),count=n,variant=variant,average=average)
        self.scale, self.log0 = self.base.scale, self.base.log0
        self.count, self.variant, self.saved = n, variant, None
        assert np.ptp(self.scale) == 0
        blocks = [samples(k)[2] for k in keys]
        raw = [a for rows in blocks for a,tag in zip(rows,"CAHF") if tag in lists]
        self.target = np.concatenate([a/norm(a) for a in raw])
        self.relative = np.concatenate([np.full(len(a),1/norm(a)) for a in raw])/self.scale[0]**2
        self.mask = np.tile(np.repeat([t in lists for t in "CAHF"],[9,18,27,27]),len(keys))
        self.degree = np.tile(np.repeat([0,0,1,2],[9,18,27,27]),len(keys))[self.mask]
        yy = [interpolation(*samples(k)[:2]) for k in keys]
        self.coeff, self.diff = [np.concatenate(x,axis=1) for x in zip(*yy)]

    def start(self, seed):
        return self.base.start(seed)

    def kernels(self, ratio):
        v = chebvander(np.asarray([ratio/RANGE]),DEG).ravel()
        return (v@self.coeff).reshape(-1,2,2), (v[:-1]@self.diff).reshape(-1,2,2)

    def witness(self, starts):
        _,x = min((self.fit(i,100) for i in range(starts)),key=lambda z:z[0])
        err,x = self.fit(x,400)
        f,logs = decoded(x,self.count,self.scale,self.variant)
        v = np.exp(logs[:,:1]+logs[:,1:]*np.array([.5,-.5]))
        ii = np.argsort(v.prod(axis=1))
        sol = dict(error=err,F=f[ii].tolist(),speeds=v[ii].tolist())
        return sol


def errors(keys, lists, sol):
    n = len(sol["speeds"])
    rows = []
    for swaps in product([False,True],repeat=n):
        def oriented(k):
            return np.array([np.asarray(a)[...,::-1] if flip else a
                             for a,flip in zip(sol[k],swaps,strict=True)])
        test = dict(F=oriented("F"),speeds=oriented("speeds"))
        parts = []
        for key in keys:
            L,avg,obs = samples(key)
            c,h,f = predict(L,test,avg)
            a = middle(L,test).reshape(18,4,4)
            parts.append([norm(z-y)/norm(y) for z,y in zip((c,a,h,f),obs)])
        rows.append(np.sqrt(np.mean(np.array(parts)**2,axis=0)))
    e = np.array(rows)
    np.testing.assert_allclose(e[:,:3],np.broadcast_to(e[0,:3],e[:,:3].shape),atol=2.e-12)
    score = np.sqrt(np.mean(e[0,[tag in lists for tag in "CAHF"]]**2))
    assert abs(score-sol["error"]) < 2.e-8
    return score,*e[0,:3],e[:,3].min(),e[:,3].max()


def jobs():
    for name, keys, channels in (("phase",(128,256),("CH","CAH")),
                                 ("even",BRANCHES[:2],("CAHF",)),
                                 ("parity",BRANCHES[1:],("CAHF",)),
                                 ("four",BRANCHES,("CAHF",))):
        for lists,n,kind in product(channels,(2,3),("balanced","free")):
            yield f"{name} {lists} {n} {kind}", (keys,lists,n,kind)


def report(train=False):
    path = Path("shared_fits.json")
    sols = {} if train else json.loads(path.read_text())
    for label, args in jobs():
        keys,lists,n,kind = args
        if train:
            sols[label] = Shared(*args).witness(10)
            path.write_text(json.dumps(sols,indent=2)+"\n")
        V = np.asarray(sols[label]["speeds"])
        assert V.shape == (n,2) and V.min()>0
        if kind == "balanced":
            assert np.all(V[:,0]==V[:,1])
        result = errors(keys,lists,sols[label])
        print(label,*[f"{x:.8f}" for x in result],f"{V.max()/V.min():.6g}",flush=True)


if __name__ == "__main__":
    report("--train" in sys.argv)
