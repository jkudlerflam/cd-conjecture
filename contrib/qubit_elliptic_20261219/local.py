"""Dense qubit spectra at rational, irrational and near-closing phases."""
from fractions import Fraction as F
from functools import lru_cache

import numpy as np


def chain(L, u, v, ring):
    # Local bra (0,-1/u,1,v*(1/u-1)).
    H = np.zeros((2**L,)*2, complex)
    for i in range(L-1+int(ring)):
        a = 1 << i
        b = 1 << ((i+1) % L)
        S = np.arange(2**L)
        S = S[(S & (a | b)) == 0]
        args = np.array([S | a, S | b, S | (a | b)])
        c = [1, -1/u, v*(1/u-1)]
        for x, p in enumerate(args):
            for y, q in enumerate(args):
                H[p, q] += c[x].conjugate()*c[y]
    return H


def check_spectrum():
    v = .43+.39j
    for theta in (F(1, 3), (3-np.sqrt(5))/2, F(1251, 5000)):
        u = np.exp(2j*np.pi*float(theta))
        print('phase', theta)
        print('L   open*L^2    ring*L^2    factor    divided')
        for L in range(4, 10):
            close = isinstance(theta, F) and (theta*L).denominator == 1
            gaps = []
            for ring in (False, True):
                e = np.linalg.eigvalsh(chain(L, u, v, ring))
                rank = L+1 if not ring or close else 2
                assert np.max(abs(e[:rank])) < 1e-10 < e[rank]
                gaps.append(e[rank]*L**2)
            w = 1. if close else abs(1-u**L)**2
            print(f'{L}   {gaps[0]:.6f}    {gaps[1]:.8f}   {w:.7g}   {gaps[1]/w:.6f}')


def tree(alpha, length):
    """Largest total chord cost on any one path. Unit radius."""
    frac = F(alpha)
    q = [1]
    prev = 0
    while frac and q[-1] <= length:
        num = int(1/frac)
        frac = 1/frac-num
        nxt = num*q[-1]+prev
        prev = q[-1]
        q.append(nxt)

    def chord(d):
        return 2*abs(np.sin(np.pi*float((d*alpha) % 1)))

    def join(a, b):
        x, c = a
        y, d = b
        if not x or not y:
            return x+y, c+d
        return x+y, max(c+chord(y), d+chord(x))

    @lru_cache(None)
    def repeat(i, m):
        if not m:
            return 0, 0.
        if m == 1:
            return unit(i)
        return join(repeat(i, m//2), repeat(i, (m+1)//2))

    @lru_cache(None)
    def unit(i):
        if i == 0:
            return 1, 0.
        m, r = divmod(q[i], q[i-1])
        return join(repeat(i-1, m), unit(i-2) if r else (0, 0.))

    block = (0, 0.)
    d = length
    for i in range(len(q)-1, -1, -1):
        m, d = divmod(d, q[i])
        block = join(block, repeat(i, m))
    assert block[0] == length
    return block[1]


if __name__ == '__main__':
    check_spectrum()
    for ratio in [F(1, 3), F(1, 10**12+37), F(39088169, 102334155),
                  F(4*10**13+1, 11*10**13)]:
        z = [tree(ratio, 10**j+123) for j in range(1, 31)]
        assert max(z) < 20
        print('largest path sum', ratio, f'{max(z):.5f}')
