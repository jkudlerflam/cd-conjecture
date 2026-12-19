"""Use only measured positive diagonal signals, with no fitted image amplitudes."""
from pathlib import Path
import sys
import numpy as np
from fit import validate, shapes


def test_identity():
    # Point insertions through arbitrary ordered locations in (0, pi).
    rng = np.random.default_rng(51)
    x, y, z = np.sort(rng.uniform(.1, 3.04, size=(500, 3)), axis=1).T
    def image(a, b):
        plus = 1/np.sin((a-b)/2)**2
        minus = 1/np.sin((a+b)/2)**2
        return (plus-minus)/(plus+minus)
    def diff(a, b):
        return np.tanh(np.log(np.tan(b/2)/np.tan(a/2)))
    ratio = image(x, y)*image(y, z)/image(x, z)
    np.testing.assert_allclose(ratio, 1+diff(x, y)*diff(y, z), atol=1e-12, rtol=0.)
    assert np.all((ratio >= 1) & (ratio <= 2))


def signals(L, bonds, c, v):
    d, b, p, q, filt = shapes(L, bonds)
    avg = lambda a: np.tensordot(filt, a, axes=1)
    p, q, vertex = avg(p), avg(q), avg(v)
    # Integer coordinates in sixteenths, thirty-seconds, sixteenths.
    for i in range(3):
        for j in range(3):
            sl = slice(4*i, 4*i+4), slice(4*j, 4*j+4)
            two = np.diag(-c[sl])
            for k in range(3):
                three = 2*np.pi*np.diag(vertex[k][sl])
                factors = np.array([(p[k, i, j]+s*q[k, i, j])/(d[i, j]+s*b[i, j])
                                    for s in (1, -1)])
                assert min(factors) > 0
                lo, hi = min(factors), max(factors)
                valid = (two > 0) & (three > 0)
                ratios = np.where(valid, three/two, np.nan)
                lower = ratios/hi
                upper = ratios/lo
                R = lower[2]/upper[0]
                threshold = (np.sqrt(R)-1)/(np.sqrt(R)+1) if R > 1 else 0. if R > 0 else np.nan
                yield [i+2, k+15, 16-2-j, hi/lo, *lower, *upper, R, threshold]


def run(path):
    rows = np.array(list(signals(*validate(path))))
    print("x y z geom lo_n lo_D1 lo_K1 lo_D2 hi_n hi_D1 hi_K1 hi_D2 R eps")
    for row in rows:
        print(*(f"{z:.7g}" for z in row))
    for label, data in [("all", rows), ("central", rows[rows[:, 1] == 16])]:
        print(label, "complete", np.sum(np.isfinite(data).all(axis=1)), "of", len(data))
        for j, name in [(3, "geom"), (6, "lo_K1"), (8, "hi_n"), (12, "R"), (13, "eps")]:
            print(label, name, f"{data[:, j].min():.6g}", f"{data[:, j].max():.6g}")


if __name__ == "__main__":
    test_identity()
    for path in sys.argv[1:]:
        run(Path(path))
