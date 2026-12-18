"""Literal ungauged occupation-space test of the Majorana signs and the two-wall offset."""
from itertools import product

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from model import CHARGE, DATA, HEADS, WALL, P, Q, Params, bond, scalar, transfer


def physical(t, u, par):
    # Set the common wall energy to zero for extraction of local blocks.
    nu = 2*par.a+2*par.R-2/t**4
    h = bond(t, u, nu, par)
    charge = (CHARGE[:, None]+CHARGE[None, :]).ravel()
    is_wall = np.isin(np.arange(7), WALL)
    mask = (is_wall[:, None].astype(int)*2 + is_wall[None, :]).ravel()
    r, c = np.nonzero(h)
    assert np.all((charge[r]-charge[c]) % 4 == 0)
    assert np.all(mask[r] == mask[c])
    assert np.array_equal(h, h.conj().T)
    return h.reshape([7]*4)


def one_head(m, h):
    states = [s for s in product(DATA+HEADS, repeat=m)
              if sum(x in HEADS for x in s) == 1]
    lookup = {s: i for i, s in enumerate(states)}
    mat = np.zeros((len(states),)*2, complex)
    for i, state in enumerate(states):
        word = (P,) + state + (P,)
        for x in range(m+1):
            block = h[:, :, word[x], word[x+1]]
            for a, b in zip(*np.nonzero(block)):
                new = word[:x]+(a, b)+word[x+2:]
                if new[0] == P and new[-1] == P:
                    mat[lookup[new[1:-1]], i] += block[a, b]
    assert np.allclose(mat, mat.T.conj()) and not mat.imag.any()
    return sp.csc_matrix(mat.real), lookup


def kron_all(factors):
    r = np.ones((1, 1))
    for f in factors:
        r = np.kron(r, f)
    return r


def predicted(n, T, u):
    one = np.eye(2)
    z, x = np.diag([1, -1]), np.eye(2)[::-1]
    y = np.array([[0, -1j], [1j, 0]])
    a = [kron_all([z]*i+[x]+[one]*(n-i-1)) for i in range(n)]
    b = [kron_all([z]*i+[y]+[one]*(n-i-1)) for i in range(n)]
    parity = kron_all([z]*n)
    op = sum(1j*T[i, j]*np.kron(a[i]@parity, a[j])
             for i, j in product(range(n), repeat=2))
    onsite = np.zeros_like(a[0], dtype=complex)
    for i in range(n-1):
        onsite += 1j*u*(a[i]@a[i+1]+b[i]@b[i+1])
    return op, onsite


def check(n, par):
    m, u = n+2, 0.375
    h = physical(1., 0., par)
    h2 = physical(0.5, 0., par)
    H, idx = one_head(m, h)
    H2, _ = one_head(m, h2)
    v = 2*(H-H2)
    k = H-v
    I = sp.eye(len(idx))
    K = sp.kron(k, I)+sp.kron(I, k)
    V = sp.kron(v, I)+sp.kron(I, v)
    solve = splu(K.tocsc()).solve
    solve_c = lambda M: solve(M.real) + 1j*solve(M.imag)
    flank = (np.kron(h[:, Q, :, P], np.eye(7)) +
             np.kron(np.eye(7), h[Q, :, P, :]))
    src = -(flank.T.conj()@flank)[:, 0].reshape(7, 7)
    assert src[0, 0] == -2 and np.count_nonzero(src) == 3
    words = list(product(DATA, repeat=n))
    S = np.zeros((K.shape[0], len(words)**2), complex)
    for c, (left, right) in enumerate(product(words, repeat=2)):
        for x1, x2 in product(HEADS, repeat=2):
            i = idx[(0,)+left+(x1,)]
            j = idx[(x2,)+right+(0,)]
            S[len(idx)*i+j, c] = src[x1, x2]
    z = solve_c(S)
    vz = V@z
    c0 = -S.T.conj()@z
    c1 = z.T.conj()@vz
    c2 = -vz.T.conj()@solve_c(vz)
    assert np.max(abs(c0+scalar(m, m, par)*np.eye(len(c0)))) < 2e-13
    assert np.max(abs(c1)) < 2e-13
    T = transfer(n, par)
    target, onsite = predicted(n, T, u)
    c2 -= np.eye(len(c2))*np.trace(c2)/len(c2)
    error = np.max(abs(c2-target))/np.max(abs(T))
    # Directly project the two-bit control, with both outer bits pinned.
    ctrl = physical(1., u, par)-h
    pinned = np.zeros_like(onsite)
    for c, w in enumerate(words):
        word = (0,)+w+(0,)
        for j in range(m-1):
            block = ctrl[:, :, word[j], word[j+1]]
            for a, b in zip(*np.nonzero(block)):
                new = word[:j]+(a, b)+word[j+2:]
                if new[0] == 0 and new[-1] == 0:
                    pinned[words.index(new[1:-1]), c] += block[a, b]
    assert np.max(abs(pinned-onsite)) < 1e-14
    print(f'n={n} virtual={len(S)} code={len(c2)} '
          f'max|T|={np.max(abs(T)):.6g} relative error={error:.3g}', flush=True)
    assert error < 1e-7


if __name__ == '__main__':
    for n in (1, 2, 3):
        check(n, Params(.75, 3., .25, .5))
