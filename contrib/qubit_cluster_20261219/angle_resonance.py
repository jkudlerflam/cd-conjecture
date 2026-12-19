"""Finite checks for the tilted real resonance curve and tagged intervals."""
import numpy as np
from scipy.optimize import brentq


def profile(c):
    r = brentq(lambda x: c*x**3+(2*c-1)*x**2+5*c*x-3*c*c, 0., 1., xtol=1e-15)
    mass = c*(r+1/r-2)
    J = np.array([[mass+2*c-1, -c], [-c, c/r]])
    d = np.linalg.solve(J, np.ones(2))
    assert abs(sum(d)-3.) < 1.e-12
    d /= d[0]+d[1]/(1-r)
    return r, mass, d


def check(angle):
    c = np.cos(2*angle)
    r, mass, d = profile(c)
    for m in range(2, 30):
        grad = np.diff(np.eye(m+1)[:, 1:-1], axis=0)
        f = mass*np.eye(m)+c*np.diff(np.eye(m), axis=0).T@np.diff(np.eye(m), axis=0)
        f[0, 0] -= 1-c
        f[-1, -1] -= 1-c
        mat = f.copy()
        mat[:2, :2] -= 1/3
        mat[-2:, -2:] -= 1/3
        matrix = grad.T @ mat @ grad
        e = np.eye(m-1)
        def shift(j):
            return np.eye(m-1, k=j) + np.eye(m-1, k=-j)
        direct = (6*c+2*mass)*e - (4*c+mass)*shift(1) + c*shift(2)
        direct[0, 0] -= 1
        direct[-1, -1] -= 1
        if m >= 3:
            direct[1, 1] -= 1/3
            direct[-2, -2] -= 1/3
        np.testing.assert_allclose(direct, matrix, atol=1e-13)
        assert np.linalg.eigvalsh(matrix)[0] > 0
        if m >= 4:
            x = np.r_[d[0], d[1]*r**np.arange(m-1)]
            rhs = np.zeros(m)
            rhs[:2] = d.sum()/3
            rhs[-1] = -(1-c*r)*x[-1]
            np.testing.assert_allclose(f@x, rhs, atol=1.e-13)
    hopping = np.exp(1j*angle)*(4*c+mass-2j*np.sin(2*angle))
    print(f"{angle:.3f}  {r:.11f}  {mass:.11f}  {abs(hopping):.11f}  {np.angle(hopping):.11f}")


if __name__ == "__main__":
    print("k      r              H              u              theta")
    for k in (0, .005, .02, .05, .1):
        check(k)
