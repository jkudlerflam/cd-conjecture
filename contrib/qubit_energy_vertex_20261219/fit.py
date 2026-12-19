"""Two- and three-point filtered strip fits. All speed units are physical."""
import sys
from pathlib import Path
import json

import numpy as np
from numpy.linalg import norm
from vertex import weight, window, NAMES

ROOT = Path(__file__).resolve().parent
CUR = ROOT.parent/"qubit_current_moments_20261219"


def validate(path):
    with np.load(path) as raw:
        meta = json.loads(str(raw["extra"]))
        W, bonds, a, b, c, h, v = (raw[k] for k in "W bonds a b c h v".split())
        tag = meta["tag"]
        assert meta["probes"] == NAMES[:4] and path.stem == tag+"_vertex"
        assert max(meta["entropy_err"], meta["internal_err"]) < 1e-8
        assert meta["run"]["model"] == dict(name="fourterm", delta=.1875, hfield=1.783)
        L = meta["run"]["L"]
        xs, w, weights = weight(L)
        np.testing.assert_allclose(W, weights, rtol=1e-13)
        np.testing.assert_array_equal(raw["xs"], xs)
        assert raw["width"] == w
        lo = np.flatnonzero(W[-1])[-1]+2
        np.testing.assert_array_equal(bonds, np.arange(lo, L-lo-1))
    assert a.shape == b.shape == (12,) and c.shape == (12, 12)
    assert v.shape == (len(bonds), 12, 12) and h.shape == (len(bonds),)
    assert all(np.isfinite(x).all() for x in (a, b, c, h, v))
    # Independent, previously measured two-point and mean checks.
    prior_scan = CUR/"data"/(tag+".npz")
    if not prior_scan.is_file():
        prior_scan = path.with_name(tag+".npz")
    with np.load(prior_scan) as old:
        extra = json.loads(str(old["extra"]))
        for key in ("tag", "record_sha256", "source_sha256", "run"):
            assert meta[key] == extra[key]
        means = old["means"]
        err = max(np.max(abs((W[:, ::-1]@means[:, :4]).ravel()-b)),
                  np.max(abs((h[1:]+h[:-1])/2-means[bonds[1:], 8])))
    if L == 128:
        with np.load(CUR/"smooth"/(tag+"_smooth.npz")) as old:
            prior = json.loads(str(old["extra"]))
            assert all(meta[k] == prior[k] for k in ("record_sha256", "source_sha256"))
            pos, = np.flatnonzero(np.max(abs(old["W"]-W[-1]), axis=1) < 1e-13)
            target = np.einsum('kj,jab->akb', W[:, ::-1], old["corr"][pos, :, :4, :4])
            err = max(err, np.max(abs(target.reshape(4, 12)-c[-4:])),
                      np.max(abs(old["left"][pos, :4]-a[-4:])))
    assert err < 1e-8
    mix = np.outer(np.tile([1, 1, -1, -1], 3), np.tile([1, 1, -1, -1], 3)) < 0
    print(tag, "old discrepancy", f"{err:.4g}", "opposite sign abs", f"{np.max(abs(c[mix])):.4g}",
          f"{np.max(abs(v[:, mix])):.4g}", "checks", meta["entropy_err"], meta["internal_err"])
    return L, bonds, c, v


def shapes(L, bonds):
    xs, w, W = weight(L)
    z = np.arange(L)+.5
    def kernel(t):
        k = np.pi/L
        # Diagonal entries have disjoint support and never contribute.
        return (k/(2*np.sin(k*np.where(t == 0, 1., t)/2)))**2
    d, b = [W@kernel(z[None, :]+s*z[:, None])@W[:, ::-1].T for s in (-1, 1)]
    y = bonds[:, None]+1.
    dl, bl = [kernel(y+s*z[None, :])@W.T for s in (-1, 1)]
    dr, br = [kernel(y+s*z[None, :])@W[:, ::-1].T for s in (-1, 1)]
    prod = lambda a, b: a[:, :, None]*b[:, None, :]
    p = prod(dl, dr)+prod(bl, br)
    q = prod(dl, br)+prod(bl, dr)
    filt = []
    for centre in [L//2+j*(L//32) for j in (-1, 0, 1)]:
        j, f = window(centre, w)
        inds = j-1-bonds[0]
        assert min(inds) >= 0 and max(inds) < len(bonds)
        row = np.zeros(len(bonds))
        row[inds] = f
        filt.append(row)
    return d, b, p, q, np.array(filt)


def regress(d, b, y):
    a = y.reshape(-1, 2, 2)/d.reshape(-1, 1, 1)
    sym = ((a+a.transpose(0, 2, 1))/2).reshape(len(a), 4)
    skew = norm(a.reshape(len(a), 4)-sym)/norm(sym)
    design = np.column_stack((np.ones(d.size), (b/d).ravel()))
    sol = np.linalg.lstsq(design, sym, rcond=None)[0]
    return (sol.reshape(2, 2, 2), sym, design, skew,
            norm(design@sol-sym)/norm(sym), np.linalg.cond(design))


def fit(d, b, p, q, corr, gamma):
    (A, B), _, _, s, err, ca = regress(d, b, -corr)
    (U, V), z, design, t, dev, cv = regress(p, q, 2*np.pi*gamma)
    model = design@np.stack([A, B]).reshape(2, 4)
    speed = max(0., np.vdot(model, z)/np.vdot(model, model))
    scalar = norm(z-model*speed)/norm(z)
    a, h = np.linalg.eigh(A)
    ans = [s, t, err, dev, ca, cv, speed, scalar, *a]
    if a[0] <= 0:
        return np.r_[ans, [np.nan]*5]
    w = h/np.sqrt(a)
    u, b = [np.linalg.eigvalsh(w.T@x@w) for x in (U, B)]
    miss = norm(V-B@np.linalg.solve(A, U))/norm(U)
    return np.r_[ans, u, b, miss]


def report(L, bonds, c, v):
    d, b, p, q, filt = shapes(L, bonds)
    combine = lambda x: np.tensordot(filt, x, axes=1)
    p, q = combine(p), combine(q)
    corr = c.reshape(3, 4, 3, 4).transpose(0, 2, 1, 3)
    gamma = combine(v).reshape(3, 3, 4, 3, 4).transpose(0, 1, 3, 2, 4)
    for label, edge, mid in [("all", slice(3), slice(3)),
                             ("inner", slice(1, 3), slice(3)),
                             ("centre", slice(3), slice(1, 2))]:
        for name, block in [("+", slice(2)), ("-", slice(2, 4))]:
            i = edge, edge
            j = mid, edge, edge
            k = block, block
            yield label, name, fit(d[i], b[i], p[j], q[j], corr[i+k], gamma[j+k])


if __name__ == "__main__":
    for name in sys.argv[1:]:
        args = validate(Path(name))
        print("set sign skew2 skew3 err2 err3 cond2 cond3 common common_err",
              "eig_A_1 eig_A_2 slow fast sign_1 sign_2 image_err")
        for label, block, row in report(*args):
            print(label, block, *(f"{x:.6g}" for x in row))
