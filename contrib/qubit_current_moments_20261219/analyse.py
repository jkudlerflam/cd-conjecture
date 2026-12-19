"""Reproduce physical checks, separate-anchor transport fits and held-out errors."""
from pathlib import Path
import json
import sys
import numpy as np

from ops import NAMES, SIGNS
from speeds import sample, norm, diagnostics

ROOT = Path(__file__).resolve().parent
GROUPS = [(slice(4), slice(4, 8), "Q"), (slice(4, 8), slice(4), "T"),
          (slice(8), slice(8), "A")]


def load(path):
    with np.load(path) as f:
        i, c, m = f["anchors"], f["corr"], f["means"]
        meta = json.loads(str(f['extra']))
    L = meta["run"]["L"]
    assert path.stem == meta["tag"] and meta["probes"] == NAMES
    assert meta["run"]["model"] == dict(name='fourterm', delta=.1875, hfield=1.783)
    np.testing.assert_array_equal(i, np.r_[L//4:L//4+4, 3*L//8:3*L//8+4])
    assert m.shape == (L, 10) and c.shape == (8, L, 10, 10)
    assert np.isfinite(c).all() and np.isfinite(m).all()
    assert (c[np.arange(L)[None, :] < i[:, None]+5] == 0).all()
    assert (c[:, L-2:] == 0).all()
    assert max(meta["entropy_err"], meta["internal_err"]) < 1e-8
    path2 = ROOT.parent/'qubit_pair_matrix_20261219'/'data'/path.name
    with np.load(path2) as f:
        old = json.loads(str(f['extra']))
        for k in ('tag', 'source_sha256', 'record_sha256', 'run'):
            assert meta[k] == old[k]
        anchors, pairs, mu = f['anchors'], f['connected'], f['means']
        chi = old['stage']['chi']
    js = np.arange(i[0], L-3)
    err = max(max(abs(m[js, 0]+.5-mu[js, 3])), max(abs(m[js, 3]+2*mu[js-1, 2].imag)))
    for k, pos in enumerate(i):
        # n centred at pos in both, D2 centred at pos starts at pos-1.
        js = np.arange(pos+5, L-3)
        if pos in anchors:
            t = list(anchors).index(pos)
            err = max(err, max(abs(c[k, js, 0, 0]-pairs[t, js, 3, 3, 0])))
        if pos-1 in anchors:
            t = list(anchors).index(pos-1)
            vals = pairs[t, js-1, 2, 2]
            err = max(err, max(abs(c[k, js, 3, 3]-2*(vals[:, 0]-vals[:, 1]).real)))
    assert err < 1e-8
    print(meta["tag"], "chi", chi, "old rows", f"{err:.3g}",
          "antiunitary off-block", f"{np.max(abs(c[:, :, np.outer(SIGNS, SIGNS) < 0])):.3g}")
    return c, i


def stacked(c, i, r, w):
    samples = [sample(c[[k]], [j], r, w) for k, j in enumerate(i)]
    return tuple(np.stack([z[t] for z in samples]) for t in (1, 2, 3))


def fit(arr, ix, iy):
    a, d, dd = arr
    A = d[ix, :4, :4].reshape(-1, 4)
    B = -a[ix, :4, 4:].reshape(-1, 4)
    T = np.linalg.lstsq(A, B, rcond=None)[0]
    yr = np.linalg.eigvals(T)
    # Opposite pairs are tested numerically, never imposed.
    roots = yr[np.argsort(abs(yr))].reshape(2, 2)
    pair_error = np.max(abs(roots.sum(axis=1)))
    def show(z):
        if abs(z.imag) < 1e-6:
            return f"{abs(z.real):.5f}"
        if abs(z.real) < 1e-6:
            return f"{abs(z.imag):.5f}i"
        return f"{abs(z.real):.4f}+{abs(z.imag):.4f}i"
    def display(y):
        return show(y[0]) if abs(y.sum()) < 1e-6 else '/'.join(map(show, y))
    U = dd[iy, :4, :4]
    Y = -a[iy, 4:, 4:]
    scalar = max(0., np.vdot(U, Y)/np.vdot(U, U))
    stat = norm(a[:, 4:, :4]+a[:, :4, 4:])/(norm(a[:, 4:, :4])+norm(a[:, :4, 4:]))
    return [*(display(row) for row in roots), np.linalg.cond(A), norm(A@T-B)/norm(B),
            norm(U@T@T-Y)/norm(Y), np.sqrt(scalar), norm(U*scalar-Y)/norm(Y),
            stat, pair_error]


def run(path):
    c, i = load(path)
    windows = [(22, 5), (28, 7), (32, 9), (36, 9), (40, 9)]
    if c.shape[1] == 256:
        windows.extend([(48, 11), (56, 13), (64, 15), (72, 17), (80, 17), (88, 19)])
    print(" r  w set    slow    fast    cond  train matrix scalar_v scalar station pair_error")
    for r, w in windows:
        arr = stacked(c, i, r, w)
        for ix, iy, label in GROUPS:
            lo, hi, cond, *e = fit(arr, ix, iy)
            print(f"{r:2} {w:2}  {label}  {lo:>8} {hi:>8} {cond:6.1f}",
                  *(f"{v:6.4f}" for v in e[:-2]), *(f"{v:.1e}" for v in e[-2:]))
    print("Original mean-first test, r=9L/32, w=L/16+1")
    L = c.shape[1]
    for ix, _, label in GROUPS[:2]:
        z = diagnostics(sample(c[ix], i[ix], 9*L//32, L//16+1))
        print(label, 'T', np.round(np.sort(z['T']), 5), 'min M0', f"{min(z['eig']):.4g}",
              'S', np.round(np.sort(z['S']), 5))


if __name__ == "__main__":
    for path in (map(Path, sys.argv[1:]) if len(sys.argv) > 1 else
                 sorted((ROOT/'data').glob('*.npz'))):
        run(path)
