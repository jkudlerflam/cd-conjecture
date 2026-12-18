"""Doubled Majorana checks, from one local spin bond and an exact sum."""
import sys
from itertools import product
from math import pi, sqrt
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'd7_majorana_20261218'))
from words import predicted  # noqa: E402


def kron_all(items):
    out = np.ones((1, 1))
    for x in items:
        out = np.kron(out, x)
    return out


def physical(J, T, u):
    # Literal two-cell spin input, including the ordered closing link.
    link, h = predicted(2, T, u)
    a = np.eye(4)
    H = sum(kron_all([a]*j+[h]+[a]*(J-1-j)) for j in range(J))
    H += sum(kron_all([a]*j+[link]+[a]*(J-2-j)) for j in range(J-1))
    close = np.kron(link, np.eye(4**(J-2))).reshape([4]*(2*J))
    perm = [1]+list(range(2, J))+[0]
    H += close.transpose(perm+[j+J for j in perm]).reshape(H.shape)
    return H


def symbol(k, T, u):
    skew = np.array([[0., 1.], [-1., 0.]])
    alpha = 2j*(np.exp(1j*k)*T-np.exp(-1j*k)*T.T+u*skew)
    beta = 2j*u*skew
    return np.r_[np.linalg.eigvalsh(alpha), np.linalg.eigvalsh(beta)]


def grids(J, nu, T, u):
    return np.concatenate([symbol(2*pi*(j+nu)/J, T, u) for j in range(J)])


def test_spectra():
    worst = 0.
    for J, T in product([3, 4], [np.eye(2), np.array([[.73, -.14], [.22, .51]])]):
        H = physical(J, T, 1.)
        for p in [0, 1]:
            use = np.array([i.bit_count() % 2 == p for i in range(4**J)])
            assert np.max(np.abs(H[use, :][:, ~use])) < 1e-13
            actual = np.linalg.eigvalsh(H[np.ix_(use, use)])
            e = grids(J, .5*(1-p), T, 1.)
            assert np.max(np.abs(np.sort(e)+np.sort(e)[::-1])) < 1e-12
            pos = np.sort(e)[2*J:]
            # The unrestricted Majorana spectrum has two parity halves.
            # Allow either vacuum parity and compare the complete list.
            diffs = []
            for q in [0, 1]:
                expect = [sum(pos[i] for i in range(2*J) if m & (1 << i))-.5*sum(pos)
                          for m in range(4**J) if m.bit_count() % 2 == q]
                diffs.append(np.max(abs(actual-np.sort(expect))))
            if J % 2 == 0 and p == 0:
                vacuum = sum(int((symbol(2*pi*(j+.5)/J, T, 1.) < 0).sum())-2
                             for j in range(J//2)) % 2
                if np.min(abs(pos)) > 1e-10:
                    assert diffs[vacuum] < 1e-11
            worst = max(worst, min(diffs))
    assert worst < 1e-11
    print('max parity-spectrum error', f'{worst:.4g}')


def test_offsets():
    # T=I and u=1. Alpha branches -4 sin(k) +/- 2. Beta energies +/-2.
    # The doubled filled energy integrand is -2 - max(2, 4 |sin(k)|).
    bulk = -.5*(2+2/3+4*sqrt(3)/pi)
    target = -pi*sqrt(3)/3
    for J in [24, 96, 384, 1536]:
        e = grids(J, .5, np.eye(2), 1.)
        parity = sum(int((symbol(2*pi*(j+.5)/J, np.eye(2), 1.) < 0).sum())-2
                     for j in range(J//2)) % 2
        assert parity == 0
        energy = .5*np.minimum(e, 0).sum()
        err = J*(energy-J*bulk)-target
        print(f'J={J:4d}  shifted ground offset {J*(energy-J*bulk):.9g}  error {err:.4g}')
    assert abs(err) < 1e-5


def test_lengths():
    # Homogeneous bulk length M+1 gives a compatible counterexample to b W.
    for b in [5, 7, 17]:
        lengths = [b+1]*b
        W = sum(abs(x-b) for x in lengths)
        assert sum(lengths) % b == 0
        assert sum(lengths) == (b+1)*W > b*W
    print('marked length saturation checked')


if __name__ == '__main__':
    test_spectra()
    test_offsets()
    test_lengths()
