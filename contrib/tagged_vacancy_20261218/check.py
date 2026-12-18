"""Small-volume diagnostics for the tagged contact argument. NumPy and SciPy."""
import itertools
import numpy as np
from scipy.linalg import eigh
from scipy.signal import fftconvolve


def gap_basis(n, q):
    for bars in itertools.combinations(range(n + q - 1), n - 1):
        yield tuple(np.diff((-1, *bars, n + q - 1)) - 1)


def gap_hopping(n, q, flux):
    states = list(gap_basis(n, q))
    labels = {g: i for i, g in enumerate(states)}
    a = np.zeros((len(states),) * 2, complex)
    for k, g in enumerate(states):
        for j in range(n):
            if g[j]:
                y = list(g)
                y[j] -= 1
                y[(j + 1) % n] += 1
                a[labels[tuple(y)], k] -= np.exp(1j * flux / n)
    return a + a.conj().T, np.array(states) == 0


def gap_tests():
    rng = np.random.default_rng(101053)
    count = 0
    peak = 0.
    for n in range(3, 7):
        for q in range(1, 6):
            h, a = gap_hopping(n, q, 0.)
            L = n + q
            rho = n / L
            e, v = eigh(h, subset_by_index=(0, 0))
            alpha = rho - np.sin(np.pi * rho)**2 / (n * L * np.sin(np.pi / L)**2)
            peak = max(peak, abs(e[0] + 2 * np.sin(np.pi * rho) / np.sin(np.pi / L)),
                       np.max(abs((abs(v[:, 0])**2 @ a) - alpha)))
            count += 1
    assert peak < 2.e-12
    print("free gap rings", count, "largest energy/contact error", f"{peak:.2e}")

    n, q = 5, 5
    h, a = gap_hopping(n, q, 0.)
    z = rng.standard_normal((n, 2, 2)) + 1j * rng.standard_normal((n, 2, 2))
    z += z.conj().transpose(0, 2, 1)
    z /= np.max(np.abs(np.linalg.eigvalsh(z)))
    w = sum(np.kron(np.diag(col), mat) for col, mat in zip(a.T, z))
    alpha = .5 - 1 / (n * (n+q) * np.sin(np.pi / (n+q))**2)
    print("s        max trace norm vs finite free contact")
    for s in [0.1, 0.01, 0.001, 0.0001]:
        mat = np.kron(h, np.eye(2)) + s*w
        e, v = eigh(mat, subset_by_index=(0, 0))
        assert np.linalg.norm(mat @ v[:, 0] - e[0]*v[:, 0]) < 1.e-11
        v = v[:, 0].reshape(-1, 2)
        worst = max(np.sum(np.abs(np.linalg.eigvalsh(
            v.conj().T @ ((col - alpha)[:, None] * v)))) for col in a.T)
        print(f"{s:<8g} {worst:.8g}")
        assert worst < s


def pairs():
    k = np.pi * .47
    print("T        opposite-side Fermi matrix element")
    for t in [128, 2048, 32768, 524288]:
        a = np.arange(1, t + 1)
        u = np.exp(1j*k*a) / np.sqrt(a)
        u /= np.linalg.norm(u)
        d = np.arange(2, 2*t + 1)
        overlap = abs(fftconvolve(u, u) @ (np.sin(k*d)/(np.pi*d)))
        print(f"{t:<8d} {overlap:.8f}")
        assert 0 < overlap < .5


def interval():
    # The exact interval formula uses a restriction of the infinite line.
    count = 0
    for m in range(1, 18):
        for q in range(0, 19):
            M = m + q - 1
            if not M:
                continue
            h = -np.eye(M, k=1) - np.eye(M, k=-1)
            e, v = np.linalg.eigh(h)
            c = v[:, :m-1] @ v[:, :m-1].T
            d = np.subtract.outer(np.arange(M), np.arange(M))
            for rho in [.22, .5, .73]:
                k = np.pi*rho
                mu = -2*np.cos(k)
                p = -2*(np.sin(k) - k*np.cos(k))/np.pi
                def sea(d):
                    return rho*np.sinc(d*rho)
                neg = mu*sea(d) + sea(d-1) + sea(d+1)
                pos = h - mu*np.eye(M) + neg
                exc = np.trace(c @ pos) + np.trace((np.eye(M) - c) @ neg)
                assert abs(exc - (sum(e[:m-1]) - mu*(m-1) - p*M)) < 2.e-12
                assert min(np.linalg.eigvalsh(neg)[0], np.linalg.eigvalsh(pos)[0]) > -1.e-12
                count += 1
    print("interval checks", count)


if __name__ == "__main__":
    gap_tests()
    interval()
    pairs()
