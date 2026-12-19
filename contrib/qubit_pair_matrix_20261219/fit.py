"""Finite-window diagnostics. Project oscillatory nuisances on the original rows."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

from blocks import K, B, TAGS, DATA, block, hermitian, validate, windows
from peaks import peaks


def chord(l, i, r, d):
    x = i[:, None]+1+d/2
    y = x+r
    f = lambda z: np.sin(np.pi*z/(2*(l+1)))
    return 2*(l+1)/np.pi * f(r)*f(x+y)/np.sqrt(f(2*x)*f(2*y))


def background(r, gap, order):
    """Column basis for nuisance components in the r-weighted signal."""
    t = 2*(r-r[0])/(r[-1]-r[0])-1
    polys = np.polynomial.legendre.legvander(t, order)
    phase = np.pi*r[:, None]*np.array([gap, 1-gap])
    harm = np.column_stack([np.ones(len(r)), np.cos(phase), np.sin(phase)])
    cols = (harm[:, :, None]*polys[:, None, :]).reshape(len(r), -1)
    assert cols.shape[1]+3 < len(r)
    q, b = np.linalg.qr(cols, mode="reduced")
    if np.linalg.cond(b) >= 1000:
        if order == 3:
            return None
        raise ValueError("ill-conditioned harmonic background")
    return q


def fit(y, r, f, q, basis):
    """Fit one real or complex amplitude and a real slope. No log of the data."""
    project = lambda v: v - basis @ (basis.T @ v)
    obs = project(y*r)
    ph = (-1.)**r if q == -1. else np.exp(1j*np.pi*q*r)
    size = np.linalg.norm(obs)

    def evaluate(p):
        ansatz = ph*r*np.mean(f**(-p), axis=0)
        v = project(ansatz)
        coeff = np.vdot(v, obs)/np.vdot(v, v).real
        residual = np.linalg.norm(obs-coeff*v)/size
        return residual, coeff, np.linalg.norm(v)/np.linalg.norm(ansatz)

    result = minimize_scalar(lambda p: evaluate(p)[0]**2, bounds=(-1., 4.),
                             method="bounded", options={"xatol": 1e-10})
    assert result.success
    return (result.x, *evaluate(result.x))


def weighted_block(y, r, basis):
    """Coefficient of (-1)^r/r after projecting the same nuisance columns."""
    sign = (-1.)**r
    w = sign - basis @ (basis.T @ sign)
    return np.einsum("r,rij->ij", w*r, y)/(w@sign)


def ratio(m):
    s = np.linalg.svd(m, compute_uv=False)
    return s[1]/s[0]


def analyze(tag):
    l, anchors, x = validate(tag)
    for label, i, r, y in windows(l, anchors, x):
        q1, q2 = sorted(k for k, _ in peaks(y[:, 4, 4, 0], 2))
        gap = q2-q1
        quad = hermitian(y)
        diag = [(f"P{d}", d, y[:, d-2, d-2, 0]) for d in (2, 3)]
        if tag.startswith("four"):
            diag.extend((name, d, quad[:, k, k]) for name, d, k in
                        zip(["Y2", "X3", "YR", "X2", "Y3"], [2, 3, 2, 2, 3], K+B))
        bases = {n: background(r, gap, n) for n in (1, 2, 3)}
        shifts = [background(r, gap+e, 2) for e in (-.002, .002)]
        m = weighted_block(quad, r, bases[2])
        k, b = block(m, K), block(m, B)
        for probe, d, val in diag:
            free, height = peaks(val)[0]
            geo = chord(l, i, r, d)
            p, res, amp, norm = fit(val, r, geo, -1., bases[2])
            pf, rf = (fit(val, r, geo, free, bases[2])[:2]
                      if probe.startswith("P") else (np.nan, np.nan))
            p1, p3 = [fit(val, r, geo, -1., bases[n])[0] if bases[n] is not None
                      else np.nan for n in (1, 3)]
            line = fit(val, r, r[None, :].astype(float), -1., bases[2])[0]
            ps, rs = (fit(val, r, geo, q1+q2, bases[2])[:2]
                      if probe.startswith("P") else (np.nan, np.nan))
            low, high = [fit(val, r, geo, -1., bg)[0] for bg in shifts]
            values = [q1, q2, free, height, p, res, amp.real, amp.imag,
                      norm, pf, rf, ps, rs, p1, p3, line, low, high, ratio(k), ratio(b),
                      k[0, 1]/k[0, 0], k[0, 2]/k[0, 0],
                      k[1, 0]/k[0, 0], k[2, 0]/k[0, 0],
                      b[0, 1]/b[0, 0], b[1, 0]/b[0, 0]]
            yield [tag, label, probe, *(f"{v:.9g}" for v in values)]


def synthetic():
    for l, gap, freq in [(128, .7905, -1.), (256, .845, -.997)]:
        r = np.arange(int(np.ceil(.1*l)), int(np.floor(.3*l))+1)
        i = l//4+np.arange(4)
        f = chord(l, i, r, 2)
        basis = background(r, gap, 2)
        amp = .03 if freq == -1. else .03-.07j
        p = .837
        rng = np.random.default_rng(147)
        for strength in [0., 1., 10.]:
            val = (amp*np.exp(1j*np.pi*freq*r)*np.mean(f**(-p), axis=0)
                   + strength*(basis@rng.normal(size=basis.shape[1]))/r)
            got, err, a, _ = fit(val, r, f, freq, basis)
            assert abs(got-p) < 1e-7 and abs(a-amp) < 1e-7 and err < 1e-7
            if freq == -1.:
                u = np.array([1., -.2, .5])
                t = val.real[:, None, None]*np.outer(u, u)
                assert ratio(weighted_block(t, r, basis)) < 1e-12
        print(l, "synthetic slopes, amplitudes and nuisance rejection passed")


if __name__ == "__main__":
    synthetic()
    tags = sys.argv[1:] or TAGS
    for tag in tags:
        assert (DATA / (tag+".npz")).is_file()
    with Path("fits.csv").open("w", newline="") as fd:
        writer = csv.writer(fd, lineterminator="\n")
        writer.writerow("tag row probe qa qb qfree peak p rms real imag retention "
                        "pfree rmsfree psum rmssum p1 p3 line low high sK sB X3r YRr X3l YRl Y3r Y3l".split())
        for tag in tags:
            writer.writerows(analyze(tag))
