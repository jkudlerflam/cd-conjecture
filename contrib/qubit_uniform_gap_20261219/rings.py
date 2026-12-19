"""Independent auxiliary matrices and the rotated physical bra."""
from itertools import product
from math import tan, pi

import numpy as np


def check_basis():
    for m, r in product(range(3, 10), [.007, .07]):
        h, u = tan(pi/m), np.exp(2j*pi/m)
        rho = r*h
        basis = np.array([[1., 1j*rho], [1j*rho, 1.]])/np.sqrt(1+rho*rho)
        row = np.array([rho**2, -r, r, 1.]) @ np.kron(basis, basis)
        v = (1-rho**2)/(-2j*rho)
        assert np.max(abs(row-r*(1+1j*h)*np.array([0., -1/u, 1., v*(1/u-1)]))) < 1e-14


def check(L, alpha):
    lm = abs(alpha)**2*L
    size = 1 << L
    B = np.zeros((size, size), complex)
    sym = np.zeros((size, L+1))
    for T in range(size):
        k = T.bit_count()
        sym[T, k] = 1
        if k:
            for j in range(L):
                if T & (1 << j):
                    continue
                ij = np.array([T, T | (1 << j)])
                vals = np.array([-alpha, 1.])
                B[np.ix_(ij, ij)] += k/(k+lm)*np.outer(vals.conj(), vals)
    sym /= np.linalg.norm(sym, axis=0)
    D = np.zeros((L-1, L+1), complex)
    for k in range(1, L):
        D[k-1, k:k+2] = np.sqrt(k/(k+lm))*np.array([-alpha*np.sqrt(L-k), np.sqrt(k+1)])
    assert np.max(abs(B@sym - sym@(D.conj().T@D))) < 1e-12
    radial = min(np.linalg.eigvalsh(D@D.conj().T))
    other = min(np.linalg.eigvalsh(B + 10*L*(sym@sym.T)))
    mask = np.where(np.array([j.bit_count() for j in range(size)]) >= 2)[0]
    rest = min(np.linalg.eigvalsh((B+10*L*(sym@sym.T))[np.ix_(mask, mask)]))
    return radial, other/min(1., lm), rest


if __name__ == '__main__':
    check_basis()
    z = np.array([check(L, (.6+.8j)*a) for L, a in
                  product(range(3, 9), [.01, .1, .3, .7, 1.])])
    print('radial gap, scaled orthogonal gap, no-single orthogonal bound')
    print('minima', z.min(axis=0))
    assert min(z.min(axis=0)) > .1
