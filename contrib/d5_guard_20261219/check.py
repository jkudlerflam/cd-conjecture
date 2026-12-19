"""Independent local-matrix and many-word checks. Run with Python and NumPy."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isclose

import numpy as np

from model import AUX, D, W, bond, endpoint, selector, terms

DATA = (0, 1)
LETTERS = (0, 1, W)


def transitions(mat):
    return {
        divmod(col, D): [(divmod(row, D), mat[row, col])
                         for row in np.flatnonzero(mat[:, col])]
        for col in range(D * D)
    }


def pair(s, i):
    return (s[i], s[(i + 1) % len(s)])


def put(s, i, output):
    a = list(s)
    a[i], a[(i + 1) % len(s)] = output
    return tuple(a)


def action(s, moves):
    for i in range(len(s)):
        for dest, coeff in moves[pair(s, i)]:
            yield put(s, i, dest), coeff


def low(s):
    return all(not (x >= W and y >= W and (x, y) != (W, W))
               for x, y in zip(s, s[1:] + s[:1]))


def virtual_return(s, moves):
    # Compute -P V (number of auxiliary pairs)^(-1) V P,
    # with zero inverse on the larger-penalty block.
    out = defaultdict(float)
    for mid, v in action(s, moves):
        pairs = [pair(mid, j) for j in range(len(s))]
        if any((x == W and y in AUX) or (y == W and x in AUX)
               for x, y in pairs):
            continue
        count = sum(x in AUX and y in AUX for x, y in pairs)
        assert count
        for i, (x, y) in enumerate(pairs):
            if x in AUX and y in AUX:
                for final, w in moves[x, y]:
                    dest = put(mid, i, final)
                    if low(dest):
                        out[dest] -= v * w / count
    return out


def effective(s, tables):
    virtual, bare = tables
    out = virtual_return(s, virtual)
    for dest, coeff in action(s, bare):
        if low(dest):
            out[dest] += coeff
    return out


def predicted(s, nu, q):
    out = defaultdict(float)
    out[s] += (5 + nu * q**2 / 2) * s.count(W)
    for i in range(len(s)):
        x, y = pair(s, i)
        guarded = s[i-1] == W or s[(i+2) % len(s)] == W
        if x == W and y == W:
            if not guarded:
                out[s] -= 12
        elif W in (x, y):
            if guarded:
                out[s] += {(W, 0): 4, (0, W): 1, (W, 1): 1, (1, W): 4}[x, y]
            else:
                out[put(s, i, (y, x))] -= 2 * (-1)**(x + y - W)
        elif guarded:
            out[s] += q * ((x, y) == (1, 0)) + q**2 * ((x, y) == (0, 0))
        for a, b, value in [
                ((W, 0), (0, 0), 2 * guarded),
                ((0, W), (0, 0), guarded),
                ((0, W), (W, W), -1)]:
            if (x, y) in (a, b):
                out[put(s, i, b if (x, y) == a else a)] += value * q
    return out


def local_checks(n):
    t = 0.5
    _, nu = selector(n)
    h = bond(n, t)
    assert h.shape == (25, 25) and np.array_equal(h, h.T)
    tables = tuple(map(transitions, terms(n, t)[1:]))
    neutral_count = 0
    aux_count = 0
    min_aux = float("inf")
    worst = 0.0
    for s in product(range(D), repeat=6):
        if not low(s):
            continue
        actual = effective(s, tables)
        if max(s) > W:
            aux_count += 1
            bound = actual[s] - sum(abs(c) for y, c in actual.items() if y != s)
            min_aux = min(min_aux, bound)
            assert bound > 0
            assert all(max(dest) > W or abs(c) < 1e-12 for dest, c in actual.items())
        else:
            neutral_count += 1
            expected = predicted(s, float(nu), t*t)
            worst = max(worst, max(abs(actual[y] - expected[y])
                                   for y in actual.keys() | expected.keys()))
    assert worst < 1e-12
    print("six-site neutral and auxiliary columns", neutral_count, aux_count)
    print(f"largest entry error {worst:.3g}, auxiliary Gershgorin floor {min_aux:g}")


def tape_checks(max_n):
    # One or two dimers, all free bits. Infer q^0, q, q^2 by interpolation
    # on the literal matrices, including all intermediate words.
    _, nu = selector(2)
    ts = (0.25, 0.5, 1.0)
    tables = [tuple(map(transitions, terms(2, t)[1:])) for t in ts]
    inv = np.linalg.inv(np.array([[1, t**2, t**4] for t in ts]))
    known = {}

    def coeff(s):
        if s not in known:
            cols = [effective(s, table) for table in tables]
            known[s] = {
                y: inv @ [col[y] for col in cols]
                for y in set().union(*cols)
            }
        return known[s]

    cnt = 0
    for lengths in [(n,) for n in range(1, max_n + 1)] + [(1, 1), (1, 2), (2, 2)]:
        for payload in product(DATA, repeat=sum(lengths)):
            word = ()
            end = []
            for n in lengths:
                word += (W, W, 1, 1) + payload[:n] + (0, 0)
                payload = payload[n:]
                end.append(len(word) - 2)
            c = coeff(word)
            assert max(abs(v[0]) for v in c.values()) < 1e-10
            assert isclose(c[word][2], len(lengths) * (1 + float(nu)), abs_tol=1e-10)
            emitted = {u: v[1] for u, v in c.items() if abs(v[1]) > 1e-10}
            assert len(emitted) == len(lengths)
            for n, pos in zip(lengths, end):
                states = [word[:j] + (W,) + word[j:pos] + word[pos+1:]
                          for j in range(pos - n - 1, pos + 1)]
                assert isclose(emitted[states[-1]], 2, abs_tol=1e-10)
                a = np.zeros((len(states), len(states)))
                for j, u in enumerate(states):
                    for y, v in coeff(u).items():
                        if abs(v[0]) > 1e-10:
                            assert y in states
                            a[states.index(y), j] = v[0]
                assert np.allclose(a, a.T)
                assert np.allclose(np.diag(a), [9] + [5] * n + [9])
                assert np.allclose(np.abs(np.diag(a, 1)), 2)
                g = np.linalg.inv(a)[-1, -1]
                assert isclose(g, float(endpoint(n + 2)), abs_tol=1e-12)
            cnt += 1
    print("literal source and ordered-tape checks", cnt)


def spacing_checks():
    count = 0
    prices = [4 * endpoint(k - 2) for k in range(4, 105)]
    for n in range(1, 65):
        r, nu = selector(n)
        assert r > 0
        for k, f in enumerate(prices, 4):
            excess = nu + 1 - f + (k + 2) * r
            assert (excess == 0 if k == n + 4 else excess > 0)
            count += 1
    for gap in range(1, 10):
        accepted = []
        for word in product(DATA, repeat=gap):
            if word[0] == 1 and word[-1] == 0:
                if word[:2] != (1, 0) and word[-2:] != (1, 0):
                    accepted.append(word)
        assert len(accepted) == (2**(gap - 4) if gap >= 4 else 0)
    print("exact rational spacing tests", count)
    print("n=2 slope and chemical shift", *selector(2))


if __name__ == "__main__":
    local_checks(2)
    tape_checks(5)
    spacing_checks()
