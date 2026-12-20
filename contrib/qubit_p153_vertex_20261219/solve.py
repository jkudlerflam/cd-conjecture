"""Simultaneous fits and explicit witnesses for the reflected strip kernels."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from numpy.polynomial.chebyshev import chebder, chebvander
from scipy.optimize import least_squares

from folded import model, normalize, pair, subsets, transform
from reference import archived, BRANCHES

RANGE = 2.4
DEG = 50


@lru_cache(maxsize=4)
def interpolate(L, average):
    # Interpolate only in log(v_R/v_L). Final scores use direct kernels.
    u = np.pi*(np.arange(DEG+1)+.5)/(DEG+1)
    V = np.cos(np.arange(DEG+1)[:, None]*u)
    V *= 2/(DEG+1)
    V[0] /= 2
    data = np.stack([np.concatenate(pair(L, x, average)).ravel()
                     for x in RANGE*np.cos(u)])
    f = V@data
    return f, chebder(f, axis=0)/RANGE


def fast(L, ratio, average):
    v = chebvander(np.asarray([ratio/RANGE]), DEG).ravel()
    f, df = interpolate(L, average)
    return (v@f).reshape(-1, 2, 2), (v[:-1]@df).reshape(-1, 2, 2)


def decoded(x, count, support, variant):
    # Coordinates in the scaled probe frame, and log speeds in physical units.
    coeff = x[:8*count].reshape(count, 4, 2)
    if variant == "equal":
        speed = np.full(count, x[-1])
    else:
        speed = x[8*count:9*count]
    ratio = x[9*count:] if variant == "free" else np.zeros(count)
    return coeff/support[None, :, None], np.stack([speed, ratio], axis=1)


class Fit:
    def __init__(self, L, rows, count=2, variant="free", region="all", metric="raw",
                 average=True):
        self.L, self.avg = L, average
        self.rows, self.count, self.variant = rows, count, variant
        self.weights = normalize(rows, region, metric)
        self.metric = metric
        self.target = transform(rows, self.weights, region)
        self.scale = np.sqrt(np.diag(self.weights[0]))
        self.mask = np.concatenate(subsets(region))
        self.degree = np.repeat([0, 1, 2], [9, 27, 27])[self.mask]
        self.relative = np.array([w[0, 0]/self.weights[0][0, 0]
                                  for w in self.weights])[self.degree]
        self.log0 = np.log(.02 if average else .18)
        self.saved = None

    def encode(self, f, logs):
        base = (f*self.scale[None, :, None]).ravel()
        if self.variant == "equal":
            return np.r_[base, np.mean(logs[:, 0])]
        extra = logs[:, 1] if self.variant == "free" else np.array([])
        return np.r_[base, logs[:, 0], extra]

    def start(self, seed):
        # A+B and A-B estimate the two reflection combinations at equal speeds.
        C = self.target[self.degree == 0]
        raw = pair(self.L, 0., self.avg)[0][self.mask[:9]]
        A, B = np.linalg.lstsq(raw[:, 0], C.reshape(len(C), 16), rcond=None)[0].reshape(2, 4, 4)
        def initial(X):
            vals, V = np.linalg.eigh((X+X.T)/2)
            return V[:, -self.count:]*np.sqrt(np.maximum(vals[-self.count:], 1.e-5))
        pos, neg = initial(A+B), initial(A-B)
        n = self.count
        rng = np.random.default_rng(1532026+seed)
        if seed < 8:
            if seed & 1:
                neg = neg[:, ::-1]
            neg = neg*np.where((seed >> (1+np.arange(n))) & 1, -1., 1.)
        else:
            pos = pos@np.linalg.qr(rng.normal(size=(n, n)))[0]
            neg = neg@np.linalg.qr(rng.normal(size=(n, n)))[0]
            neg[:, 0] *= (-1.)**seed
        f = np.stack([(pos+neg).T, (pos-neg).T], axis=-1)/2
        logs = np.zeros((n, 2))
        logs[:, 0] = self.log0 + rng.uniform(-1, .5, n)
        logs[:, 1] = rng.uniform(-.5, .5, n)
        return self.encode(f/self.scale[None, :, None], logs)

    def kernels(self, ratio):
        return fast(self.L, ratio, self.avg)

    def evaluate(self, x):
        if self.saved is not None and np.array_equal(self.saved[0], x):
            return self.saved[1:]
        count = self.count
        F = x[:8*count].reshape(count, 4, 2)
        _, logs = decoded(x, count, self.scale, self.variant)
        residual = -self.target.copy()
        J = np.zeros((len(x), *residual.shape))
        for i, (f, (v, ratio)) in enumerate(zip(F, logs)):
            coeffs, derivatives = self.kernels(ratio)
            factor = (self.relative*np.exp(v*self.degree))[:, None, None]
            M = factor*coeffs[self.mask]
            z = f@M@f.T
            residual += z
            if self.variant == "free":
                J[9*count+i] = f@(factor*derivatives[self.mask])@f.T
            index = -1 if self.variant == "equal" else 8*count+i
            J[index] += z*self.degree[:, None, None]
            tmp = J[8*i:8*(i+1)].reshape(4, 2, len(z), 4, 4)
            l, r = (M@f.T).transpose(1, 0, 2), (f@M).transpose(2, 0, 1)
            for j in range(4):
                tmp[j, :, :, j, :] += l
                tmp[j, :, :, :, j] += r
        self.saved = (x.copy(), residual.ravel(), J.reshape(len(x), -1).T)
        return self.saved[1:]

    def direct(self, x):
        return model(self.L, *decoded(x, self.count, self.scale, self.variant), self.avg)

    def fit(self, start, limit=140):
        x = start if isinstance(start, np.ndarray) else self.start(start)
        n = self.count
        lo = np.full(len(x), -np.inf)
        hi = np.full(len(x), np.inf)
        lo[8*n:], hi[8*n:] = self.log0-6, self.log0+4
        if self.variant == "free":
            lo[-n:], hi[-n:] = -RANGE, RANGE
        res = least_squares(lambda z: self.evaluate(z)[0], x, jac=lambda z: self.evaluate(z)[1],
                            bounds=(lo, hi), max_nfev=limit, ftol=2.e-12, xtol=2.e-12,
                            gtol=2.e-12)
        return norm(res.fun)/norm(self.target), res.x

    def solution(self, starts=10):
        _, x = min((self.fit(i) for i in range(starts)), key=lambda z: z[0])
        score, x = self.fit(x, 500)
        pred = self.direct(x)
        err = [z-y for y, z in zip(self.rows, pred)]
        direct = transform(err, self.weights)[self.mask]
        # The final error is recomputed independently of interpolation.
        assert abs(norm(direct)/norm(self.target)-score) < 2.e-8
        f, logs = decoded(x, self.count, self.scale, self.variant)
        v = np.exp(logs[:, :1]+logs[:, 1:]*np.array([.5, -.5]))
        order = np.argsort(v.prod(axis=1))
        return dict(error=float(norm(direct)/norm(self.target)), F=f[order].tolist(),
                    speeds=v[order].tolist(), parts=[float(norm(direct[self.degree == j]))
                                                     for j in range(3)])


def summary(L, rows, average=True, starts=10):
    answers = {}
    for region in ("all", "inner", "central"):
        for metric in ("raw", "unit"):
            tasks = [(1, "free"), (2, "equal"), (2, "balanced"), (2, "free")]
            if region != "all":
                tasks = tasks[-2:]
            for count, mode in tasks:
                problem = Fit(L, rows, count, mode, region, metric, average)
                out = problem.solution(starts=starts)
                key = f"{region} {metric} {count} {mode}"
                answers[key] = out
                print(key, f"{out['error']:.7f}", "|", *[f"{z:.6g}" for z in out["parts"]],
                      "|", *[f"{z:.7g}" for z in np.ravel(out["speeds"])], flush=True)
    return answers


if __name__ == "__main__":
    out = {}
    for branch in BRANCHES:
        print(branch, flush=True)
        out[branch] = summary(*archived(branch), average=False)
    Path("four_witnesses.json").write_text(json.dumps(out, indent=2)+"\n")
