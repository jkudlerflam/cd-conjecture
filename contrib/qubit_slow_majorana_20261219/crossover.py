"""Entropy checks for the doubled free slow reference, on the infinite grid limit."""
import numpy as np


def modes(n, mass, grid=65536):
    # z normalized to 1. Midpoint quadrature also avoids k=pi at zero mass.
    k = 2*np.pi*(np.arange(grid)+.5)/grid
    off = (mass-1) - (mass+1)*np.exp(1j*k)
    a = np.fft.fft(off/abs(off))/grid
    r = np.arange(n)[:, None]-np.arange(n)
    h = a[r % grid]*np.exp(-1j*np.pi*r/grid)
    return np.linalg.svd(h, compute_uv=False)


def measure(n, mass, grid=65536):
    p = np.clip((1-modes(n, mass, grid))/2, 0., .5)
    terms = -p*np.log(np.maximum(1e-100, p))-(1-p)*np.log1p(-p)
    return 2*np.array([sum(terms), sum(np.sqrt(p*(1-p)))])


if __name__ == '__main__':
    for scale in (8, 16, 32, 64):
        t = 1/scale
        a = measure(scale, 0)
        b = measure(scale, t)
        c = measure(4*scale, t)
        check = measure(4*scale, t, 32768)
        assert np.max(abs(check-c)) < 1e-4
        print('1/m', scale, 'S0(m^-1) %.7f Sm(m^-1) %.7f Sm(4/m) %.7f' % (a[0], b[0], c[0]),
              'boundary %.6f %.6f %.6f' % (a[1], b[1], c[1]))
