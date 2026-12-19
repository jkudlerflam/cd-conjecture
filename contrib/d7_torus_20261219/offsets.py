"""Check the parity cosets against spin diagonalization and full grid products."""
from itertools import product
from math import pi
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'d7_scaling_20261218'))
from check import physical  # noqa: E402


def ev(k, d, u):
    # T = I + d J0/2, alpha block eigenvalues and beta block
    a = -4*np.sin(k)
    b = 2*(u+d*np.cos(k))
    return np.stack([a+b, a-b, np.full_like(a, 2*u), np.full_like(a, -2*u)])


def band(d, u):
    roots = np.arccos(np.roots([4+d*d, 2*d*u, u*u-4]))
    roots.sort()
    v = 2*np.sqrt(4+d*d-u*u)
    endpoints = (int(u+d > 0), int(u-d > 0))
    bulk = quad(lambda k: -abs(ev(k, d, u)).sum()/(4*pi),
                0., pi, points=roots, epsabs=1e-13)[0]
    return roots, v, endpoints, bulk


def coset(J, odd, roots, eps):
    delta = (1-odd)/2
    signed = np.array([-1, 1])*J*roots/(2*pi)
    shift = .5*odd
    # Coordinates z before absorbing the integer offset in y.
    required = (J*eps[1]+odd*(1+sum(eps))) % 2
    nearest = np.array([-1, 1])*(np.floor(J*roots/(2*pi)-delta)+delta+.5)
    assert np.all(np.abs(nearest-signed) <= .5+1e-13)
    return signed, shift, required, (int(nearest.sum())-required) % 2


def modes(J, odd, d, u):
    k = (2*pi/J)*(np.arange(J)+(1-odd)/2)
    return np.sort(ev(k, d, u).ravel())[2*J:]


def test(d, u=.47):
    roots, v, eps, bulk = band(d, u)
    print('d', d, 'Pfaffian bits', eps)
    worst = 0.
    for J in (3, 4):
        H = physical(J, np.array([[1., d/2], [-d/2, 1.]]), u)
        for odd in (0, 1):
            _, _, _, need = coset(J, odd, roots, eps)
            values = modes(J, odd, d, u)
            mask = [i for i in range(4**J) if i.bit_count() % 2 == odd]
            eig = np.linalg.eigvalsh(H[np.ix_(mask, mask)])
            expect = np.sort([z@values-values.sum()/2
                              for z in product((0, 1), repeat=2*J) if sum(z) % 2 == need])
            worst = max(worst, np.max(abs(eig-expect)))
    print(f'  spin spectrum maximum absolute error {worst:.3g}')
    assert worst < 1e-10
    a = .19
    osc = np.exp(2*pi*a*2*v/24)/np.prod(1-np.exp(-2*pi*a*v*np.arange(1, 60)))**2
    for J0 in (32, 128, 512, 1024):
        err = 0.
        for J, odd in product((J0, J0+1), (0, 1)):
            y, shift, required, need = coset(J, odd, roots, eps)
            values = modes(J, odd, d, u)
            coeff = np.exp(-a*J*(-.5*values.sum()-J*bulk))
            weights = np.exp(-a*J*values)
            proj = .5*(np.prod(1+weights)+(-1)**need*np.prod(1-weights))
            lattice = np.floor(y)+shift+np.array(list(product(range(-9, 10), repeat=2)))
            z = lattice[lattice.sum(axis=1) % 2 == required]
            theta = np.exp(-pi*a*v*((z-y)**2).sum(axis=1)).sum()
            err = max(err, abs(coeff*proj-osc*theta))
        print(f'  J {J0},{J0+1} maximum sector trace error {err:.3g}')
    assert err < 3e-4


if __name__ == '__main__':
    for d in (.31, 1.1, -1.1):
        test(d)
