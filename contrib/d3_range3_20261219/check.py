"""Literal local rows, reachable carrier paths and spacing slacks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

import numpy as np
from model import ABC, WORDS, operators, bond, green, controls

Q, M, D, W, V = operators()


def changes(H):
    return {x: [(WORDS[j], H[i, j]) for j in np.flatnonzero(H[i])]
            for i, x in enumerate(WORDS)}


WALK, SOURCE = changes(W), changes(V)


@lru_cache(None)
def prices(x):
    a = [WORDS.index((x+x)[j:j+3]) for j in range(len(x))]
    return tuple(int(sum(h[a, a])) for h in (Q, M, D))


def moves(x, table, project=True):
    out = Counter()
    for j in range(len(x)):
        s = x[j:]+x[:j]
        for w, v in table[s[:3]]:
            z = w+s[3:]
            y = z[-j:]+z[:-j]
            out[y] += v
    return {y: v for y, v in out.items() if v and (not project or prices(y)[0] == 0)}


def neutral(x):
    assert prices(x)[:2] == (0, 0) and not moves(x, WALK, False)
    starts = moves(x, SOURCE)
    for y, val in starts.items():
        j, = [i for i, a in enumerate(x) if a != y[i]]
        z = x[j:]+x[:j]
        k = z.index('C')
        assert z[-3:] == 'CC1' and z[0] == '0' and k >= 2 and val == 1
        data = z[1:k-1]
        path = []
        for i in range(k-1):
            v = data[:i]+'C'+data[i:]+z[k-1:]
            path.append(v[-j:]+v[:-j])
        for i, h in enumerate(path):
            assert prices(h)[1:] == (3, prices(x)[2])
            assert moves(h, WALK) == {path[u]: -(-1)**int(data[min(i, u)])
                                     for u in (i-1, i+1) if 0 <= u < len(path)}
            assert [a for a in moves(h, SOURCE) if prices(a)[1] == 0] == ([x] if i == 0 else [])
    expected = sum((x+x)[i:i+5] in ['CC100', 'CC101'] for i in range(len(x)))
    assert len(starts) == expected
    return len(starts)


def main():
    mat = bond(3, .12)
    assert np.allclose(mat, mat.T)
    print('diagonals and pairs', np.count_nonzero(mat.diagonal()), np.count_nonzero(np.triu(mat, 1)))
    a = b = c = 0
    for L in range(5, 10):
        for word in product(ABC, repeat=L):
            x = ''.join(word)
            q, mass, d = prices(x)
            if q:
                continue
            a += 1
            assert mass >= 0
            m = moves(x, WALK)
            assert sum(abs(v) for v in m.values()) <= 2*mass/3
            assert all(prices(y) == (q, mass, d) for y in m)
            if mass == 0:
                b += 1
                c += neutral(x)
    print('low columns, neutral columns and paths', a, b, c)
    gaps = ['1'+''.join(w)+'0' for k in range(4) for w in product('01', repeat=k)]
    count = sum(neutral('CC'+x+'CC'+y) for x, y in product(gaps, repeat=2))
    print('two-marker ordered tests', len(gaps)**2, 'paths', count)
    G = [green(i) for i in range(82)]
    for n in range(1, 41):
        nu, r = controls(n)
        margin = G[n+1]-G[n]-r
        assert min(nu, r, margin) > 0
        assert all(nu+r*(j+4)-g >= margin*abs(j-n-1) for j, g in enumerate(G))
        if n in (1, 2, 4, 8, 16, 32, 40):
            print(n, float(nu), float(r), float(margin))
    for n in (2, 4, 8, 16, 32, 64, 128):
        a = 2+F(1, n*n)
        nu, r = controls(n, a)
        margin = green(n+1, a)-green(n, a)-r
        assert margin > 0
        print('near threshold', n, float(nu), float(n*n*r), float(n**3*margin))


if __name__ == '__main__':
    main()
