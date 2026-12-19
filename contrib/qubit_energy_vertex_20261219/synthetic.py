"""Generate independent folded Gaussian contractions and recover the two speeds."""
import numpy as np
from fit import report, weight


def test(L):
    xs, w, W = weight(L)
    lo = np.flatnonzero(W[-1])[-1]+2
    bonds = np.arange(lo, L-lo-1)
    k = np.pi/L
    def corr(x, y):
        return -k*k/(2-2*np.cos(k*(x-y)))
    c = np.zeros((12, 12))
    v = np.zeros((len(bonds), 12, 12))
    speeds = [.057, .293]
    for block, signs in enumerate([[1, -1], [-1, -1]]):
        F = np.array([[.35, .19], [-.11, .23]])+.03*block
        for a, (speed, s) in enumerate(zip(speeds, signs)):
            for i, l in enumerate(W):
                I = slice(4*i+2*block, 4*i+2*block+2)
                ix = np.flatnonzero(l)
                for j, r in enumerate(W[:, ::-1]):
                    J = slice(4*j+2*block, 4*j+2*block+2)
                    iz = np.flatnonzero(r)
                    outer = np.outer(F[:, a], F[:, a])
                    for u in [1, -1]:
                        for t in [1, -1]:
                            x = u*(ix+.5)
                            z = t*(iz+.5)
                            coef = outer*(s if u*t < 0 else 1)
                            c[I, J] += coef*(l[ix]@corr(x[:, None], z)@r[iz])
                            for refl in [1, -1]:
                                y = refl*(bonds+1.)
                                g = (l[ix]@corr(x[:, None], y))*(corr(y[:, None], z)@r[iz])
                                v[:, I, J] += 2*(speed/(4*np.pi))*g[:, None, None]*coef
    residual = []
    for label, name, row in report(L, bonds, c, v):
        goal = np.array(speeds+sorted(signs if name == '-' else [1, -1]))
        residual.extend([*row[:4], *abs(row[10:14]-goal), row[14]])
        assert row[7] > row[3]+.01
    assert max(residual) < 1e-10
    print(L, "worst absolute error", f"{max(residual):.4g}")


if __name__ == "__main__":
    for n in [128, 256]:
        test(n)
