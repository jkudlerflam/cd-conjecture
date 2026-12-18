"""Literal bond check. No Jordan-Wigner transformation in the word-space returns."""
from itertools import product
import sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from bond import DATA, HEADS, W, A, B, X, Controls, terms, bond, charge
from finite import Q, base, exact
sys.path.append(str(base))
from words import predicted


def transitions(mat, word):
    for j, (a, b) in enumerate(zip(word, word[1:])):
        block = mat[:, :, a, b]
        for x, y in zip(*np.nonzero(block)):
            yield word[:j]+(x, y)+word[j+2:], block[x, y]


def junction(t):
    out = {}
    for first, e in transitions(t['emit'], (W, W, W)):
        for last, b in transitions(t['bridge'], first):
            out[last] = out.get(last, 0.) + e*b
    return out


def one_head(n, t):
    basis = [(W,)+s+(W,) for s in product(DATA+HEADS, repeat=n+1)
             if sum(x in HEADS for x in s) == 1]
    lookup = {s: i for i, s in enumerate(basis)}

    def matrix(key):
        H = np.zeros((len(basis), len(basis)), complex)
        for j, word in enumerate(basis):
            for target, a in transitions(t[key], word):
                H[lookup[target], j] += a
        assert not H.imag.any() and np.array_equal(H, H.T)
        return H.real

    high = np.flatnonzero(np.diag(matrix('penalty')))
    low = np.flatnonzero(np.diag(matrix('penalty')) == 0)
    indices = {basis[i][1:-1]: j for j, i in enumerate(low)}
    p, v, c = matrix('walk'), matrix('read'), matrix('counter')
    s = matrix('switch')[np.ix_(low, high)]
    b = p[np.ix_(low, high)]
    assert np.array_equal(c[np.ix_(low, low)], s@s.T)
    assert not np.any(s@v[np.ix_(high, low)])
    return indices, [sp.csc_matrix(m) for m in
                     (p[np.ix_(low, low)], v[np.ix_(low, low)], -s@b.T-b@s.T)]


def check(n, par):
    t = terms(par)
    states, mats = one_head(n, t)
    size = len(states)
    I = sp.eye(size)
    K, G, D = [(sp.kron(m, I)+sp.kron(I, m)).tocsc() for m in mats]
    solve = splu(K).solve
    inv = lambda M: solve(M.real)+1j*solve(M.imag)
    src = junction(t)
    assert src == {(X, W, B): par.xi, (B, W, A): 1j}
    words = list(product(DATA, repeat=n))
    S = np.zeros((size**2, len(words)**2), complex)
    for c, (l, r) in enumerate(product(words, repeat=2)):
        for (x, _, y), amp in src.items():
            S[states[l+(x,)]*size+states[(y,)+r], c] += amp

    T, F, *_ = exact(n, Q(3, 4), Q(3), Q(1, 4), Q(1, 2))
    cast = lambda x: int(x.p)/int(x.q)
    data = np.array([[cast(q) for q in row] for row in T.tolist()])
    target, onsite = predicted(n, data, 1.)
    # Expand the two external vectors in S^* K(g)^(-1) D K(g)^(-1) S.
    a0 = inv(S)
    a1 = -inv(G@a0)
    a2 = -inv(G@a1)
    assert np.max(abs(S.T.conj()@a0-cast(F)*np.eye(S.shape[1]))) < 1e-12
    assert np.max(abs(a0.T.conj()@(D@a0))) < 1e-13
    assert np.max(abs(a1.T.conj()@(D@a0)+a0.T.conj()@(D@a1))) < 1e-13
    result = a0.T.conj()@(D@a2)+a1.T.conj()@(D@a1)+a2.T.conj()@(D@a0)
    diff = np.max(abs(target-result))/np.max(abs(data))
    assert diff < 1e-10
    # At zero switch the entire same-side heat return must be scalar, even at g=1/2.
    solve_half = splu(K+0.5*G).solve
    scalar = S.T.conj()@(solve_half(S.real)+1j*solve_half(S.imag))
    assert np.max(abs(scalar-scalar[0, 0]*np.eye(len(scalar)))) < 1e-12
    ctrl = np.zeros_like(onsite)
    for j, word in enumerate(words):
        for out, amp in transitions(t['exchange'], word):
            ctrl[words.index(out), j] += amp
    assert np.array_equal(ctrl, onsite)
    print(f'n={n}, virtual={size**2}, occupations={len(target)}, relative error={diff:.2g}')


def physical(par):
    H = bond(.5, .375, .125, par)
    assert np.array_equal(H, H.T.conj())
    h = H.reshape([6]*4)
    assert np.count_nonzero(H-np.diag(np.diag(H))) == 26
    for pair in product(range(6), repeat=2):
        for out, amp in transitions(h, pair):
            if pair == out:
                continue
            assert sum(x not in DATA for x in pair) == sum(x not in DATA for x in out)
            for before in ((), (W,)):
                assert charge(before+pair) == charge(before+out)
    print('physical transitions, Hermiticity and ordered charge passed')


if __name__ == '__main__':
    params = Controls(.75, 3., .25, .5)
    physical(params)
    for size in (1, 2, 3):
        check(size, params)
