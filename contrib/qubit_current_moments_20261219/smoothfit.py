"""Two filtered insertions. Fit right transport and folded stress correlations."""
import json
from pathlib import Path
import sys

import numpy as np

from analyse import fit, ROOT
from ops import NAMES, SIGNS
from speeds import window, diagnostics, norm


def load(path):
    with np.load(path) as f:
        meta = json.loads(str(f['extra']))
        W, grid, left, mu, c = (f[key] for key in ('W', 'grid', 'left', 'means', 'corr'))
    tag = meta['tag']
    assert path.stem == tag+'_smooth' and meta['probes'] == NAMES
    assert max(meta['entropy_err'], meta['internal_err']) < 1e-8
    L = meta['run']['L']
    assert c.shape == (6, L, 10, 10) and W.shape == (6, L)
    assert left.shape == (6, 10) and mu.shape == (L, 10)
    assert all(np.isfinite(z).all() for z in (mu, left, c))
    widths = [4, 5, 7] if L == 128 else [5, 7, 11]
    np.testing.assert_array_equal(grid, [(x, w) for x in [L//4, 3*L//8] for w in widths])
    stop = []
    for a, (x, w) in enumerate(grid):
        i, z = window(x, w)
        expected = np.zeros(L)
        expected[i] = z
        np.testing.assert_allclose(expected, W[a], rtol=1e-13)
        assert not np.any(c[a, :i[-1]+5]) and not np.any(c[a, L-2:])
        stop.append(i[-1]+5)
    prior_scan = ROOT/"data"/(tag+".npz")
    if not prior_scan.is_file():
        prior_scan = path.with_name(tag+".npz")
    with np.load(prior_scan) as f:
        old = json.loads(str(f['extra']))
        for k in ('tag', 'source_sha256', 'record_sha256', 'run', 'probes'):
            assert meta[k] == old[k]
        mus = f['means']
    du = np.max(abs(mu[min(stop):L-2]-mus[min(stop):L-2]))
    # Raw anchors start at L/4. Only compare preaverages with complete support.
    available = np.array([min(np.flatnonzero(row)) >= L//4 for row in W])
    dl = np.max(abs((W@mus-left)[available]))
    assert max(du, dl) < 1e-8
    anti = np.max(abs(c[:, :, np.outer(SIGNS, SIGNS) < 0]))
    print(tag, "mean errors", f"{du:.3g}", f"{dl:.3g}", 'antiunitary', f'{anti:.3g}')
    return grid, c


def kernels(L, x, w, r):
    i, z = window(x, w)
    j, a = window(x+r, w)
    assert j[0]-i[-1] >= 8 and j[-1]+3 <= L-3
    dr = (j[None, :]-i[:, None]).astype(float)
    sr = j[None, :]+i[:, None]+1.
    k = np.pi/L
    def folded(p, sign):
        def kern(u):
            return (k/(2*np.sin(k*u/2)))**p
        return z@(kern(dr)+sign*kern(sr))@a
    moments = [z@(dr**-p)@a for p in (2, 3, 4)]
    return moments, np.array([[folded(4, s), -4*k*k*folded(2, s)] for s in (1, -1)])


def sample(c, x, w, r):
    weights, shape = kernels(len(c), x, w, r)
    j, z = window(x+r, w)
    data = np.einsum('r,srij->sij', z, c[j[None, :]+np.arange(-3, 4)[:, None]])
    stress = 4*np.pi**2 * np.diag(data[3])[8:]
    d1 = np.array([-1., 9, -45, 0, 45, -9, 1])/60
    d2 = np.array([2., -27, 270, -490, 270, -27, 2])/180
    row = data[:, :8, :8]
    return (weights, row[3], *(np.einsum('s,sij->ij', d, row) for d in [d1, d2])), shape, stress


def stress_fit(shapes, values):
    K, y = np.array(shapes), np.array(values)
    results = []
    for index in (0, 1):
        scale = K[:, index, 0]
        X = K[:, index]/scale[:, None]
        Y = y[:, index]/scale
        a, b = np.linalg.lstsq(X, Y, rcond=None)[0]
        err = norm(X@[a, b]-Y)/norm(Y)
        results.extend([a, b, err])
    return results


def transport(data):
    d = diagnostics(data)
    ans = [np.min(d['eig'])]
    for kind in ['B', 'Q', 'T', 'S']:
        if kind not in d:
            ans.extend([np.nan, np.nan])
        else:
            roots = np.array(d[kind], complex)
            if kind in ['S', 'Q']:
                roots = np.sqrt(roots)
            ans.extend([min(abs(roots)), max(abs(roots))] if max(abs(roots.imag)) < 1e-6
                       else [np.nan, max(abs(roots))])
    return ans


def run(path):
    grid, c = load(path)
    L = c.shape[1]
    rs = range(28, 57, 4) if L == 128 else range(32, 113, 8)
    for w in sorted(set(grid[:, 1])):
        ix, = np.where(grid[:, 1] == w)
        shapes, values = [], []
        print('width', w)
        print('r set minM Bmin Bmax sqrtQmin sqrtQmax Tmin Tmax sqrtSmin sqrtSmax A2raw A4raw')
        for r in rs:
            if r < 6*(w-1)+8:
                continue
            both = []
            for label, a in zip('QT', ix):
                data, shape, stress = sample(c[a], *grid[a], r)
                shapes.append(shape)
                values.append(stress)
                both.append(data)
                print(r, label, *(f'{x:.5g}' for x in transport(data)+list(stress/shape[:, 0])))
            arr = [np.stack([d[j] for d in both]) for j in (1, 2, 3)]
            lo, hi, cond, train, test, v, scalar, stat, pairing = fit(arr, slice(2), slice(2))
            print(r, 'A T', lo, hi, *(f'{x:.4g}' for x in
                                      [cond, train, test, v, scalar, stat, pairing]))
        for label, sl in [('Q', slice(0, None, 2)), ('T', slice(1, None, 2)),
                          ('both', slice(None)), ('far', slice(2*(len(shapes)//4), None))]:
            out = stress_fit(shapes[sl], values[sl])
            print('stress A2 B2 err A4 B4 err', label, *(f'{v:.6g}' for v in out))


if __name__ == '__main__':
    for file in (map(Path, sys.argv[1:]) if len(sys.argv)>1 else sorted((ROOT/'smooth').glob('*.npz'))):
        run(file)
