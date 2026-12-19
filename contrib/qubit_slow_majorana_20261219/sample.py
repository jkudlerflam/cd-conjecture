"""Check the folded derivative, its norm bound and occupation summation."""
import numpy as np


def check(n):
    eye = np.eye(n)
    S = np.roll(eye, -1, axis=0)
    S[-1, 0] = -1.
    H = 2j*(S-S.T)
    K = 2j*((-1.)**np.arange(n))[:, None]*(S+S.T)
    assert np.max(abs(H@K+K@H)) == 0
    assert np.max(abs(K.conj().T-K)) == 0
    k = np.pi*np.arange(1, n, 2)/n
    z = 4/np.pi**2
    for tau in (0., 1e-5, -.22, z):
        e, q = np.linalg.eigh(tau*H-z*K)
        exact = 4*np.sqrt(tau**2*np.sin(k)**2+z**2*np.cos(k)**2)
        assert np.allclose(e[:n//2], -np.sort(exact)[::-1], rtol=0, atol=1e-12)
        assert np.all(np.linalg.norm(K@q, axis=0) <= abs(e)/z+1e-12)
    print(n, 'folded spectra and derivative bounds pass')


def sum_bound():
    for lam in (16, 32, 64, 128):
        n = lam**2
        k = np.pi*np.arange(1, n, 2)/n
        e = 4*(4/np.pi**2)*abs(np.cos(k))
        ave = np.mean(np.minimum(1, 1/lam+1/(lam*e)**2))
        print(lam, 'scaled occupation envelope %.6f' % (lam*ave))
        assert lam*ave < 2


if __name__ == '__main__':
    for size in (4, 16, 64, 128):
        check(size)
    sum_bound()
