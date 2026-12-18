"""Positive kinetic localization and counting-string checks. NumPy only."""
import itertools
import numpy as np


def cover(n, L):
    sets = list(itertools.combinations(range(L), n))
    index = {a: i for i, a in enumerate(sets)}
    # Label r is the rank of the first occupied site from the seam.
    def bilinear(x, u, v):
        # c^+_(x+u) c_(x+v), ordered within the chart about x
        b = np.zeros((n*len(sets),)*2, complex)
        a, z = (x+u) % L, (x+v) % L
        for S, i in index.items():
            if z not in S or (a in S and a != z):
                continue
            new = tuple(sorted([s for s in S if s != z] + [a]))
            sign = (-1)**sum((x+w) % L in S for w in range(min(u, v)+1, max(u, v)))
            for r in range(n):
                rr = (r - ((x+u)//L - (x+v)//L)) % n
                b[index[new]*n+rr, i*n+r] = sign
        return b
    return sets, bilinear


def test_cover():
    rng = np.random.default_rng(614)
    checks = 0
    peak = 0.
    for L, n in [(6, 2), (7, 3), (8, 4), (8, 5)]:
        sets, bilinear = cover(n, L)
        f = rng.normal(size=5) + 1j*rng.normal(size=5)
        f /= np.linalg.norm(f)
        v = rng.normal(size=(len(sets), n)) + 1j*rng.normal(size=(len(sets), n))
        v /= np.linalg.norm(v)
        vv = v.ravel()
        overlap = np.empty((L, 5, 5), complex)
        for x, i, j in itertools.product(range(L), range(5), range(5)):
            overlap[x, i, j] = np.vdot(vv, bilinear(x, i-2, j-2) @ vv)
        left = np.einsum("xij,i,j->", overlap, f, f.conj())
        right = 0.
        # The physical chart occupation basis, projected to the cyclic characters.
        for mode in range(n):
            theta = 2*np.pi*mode/n
            z = v @ np.exp(-1j*theta*np.arange(n))/np.sqrt(n)
            phase = (-1)**(n-1) * np.exp(1j*theta)
            k = (2*np.pi*np.arange(L)-np.angle(phase))/L
            symbol = np.exp(-1j*np.outer(k, np.arange(-2, 3))) @ f
            U = np.exp(1j*np.outer(np.arange(L), k))/np.sqrt(L)
            kernel = (U*abs(symbol)**2) @ U.conj().T
            for i, S in enumerate(sets):
                for b in S:
                    for a in range(L):
                        if a != b and a in S:
                            continue
                        new = tuple(sorted([s for s in S if s != b] + [a]))
                        sign = (-1)**sum(min(a, b)<s<max(a, b) for s in S)
                        right += z[sets.index(new)].conj()*z[i]*sign*kernel[a, b]
            checks += 1
        peak = max(peak, abs(left-right))
        assert abs(left-right) < 2.e-12, (L, n, left, right)
    print("chart/twist checks", checks, "peak error", f"{peak:.2e}")


def test_count():
    count = 0
    for n in [3, 7, 14, 32, 89]:
        for rho in [.31, .5, .77]:
            x = np.arange(n)
            c = rho*np.sinc(rho*np.subtract.outer(x, x))
            for k in [.02, .3, 1., np.pi]:
                z = np.exp(1j*k)
                a = np.eye(n, dtype=complex) + (z-1)*c
                for sites in [[], [0], [0, n-1]]:
                    u = np.full(n, z, dtype=complex)
                    u[sites] *= -1
                    mat = np.eye(n) + (u[:, None]-1)*c
                    loss = np.sum((u-1).conj()*(u-1)*np.diag(c))
                    loss -= np.sum(c*c * np.outer((u-1).conj(), (u-1)))
                    assert -1e-10 <= loss.real
                    assert abs(np.linalg.det(mat))**2 <= np.exp(-loss.real)+1.e-11
                    if not sites:
                        assert np.max(abs(mat-a)) < 1e-13
                    count += 1
    print("counting-string determinant checks", count)


if __name__ == "__main__":
    test_cover()
    test_count()
