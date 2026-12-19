"""Check the complete four-letter wall reduction at w=5 and g=3.

An integer coefficient at power k denotes 12 times the coefficient of
r**(k/2).  The high charge at one W or one WW is 1, 2, 3 or 4.
"""
from collections import defaultdict
from itertools import product
from compile import C, W, a, b, change

f = tuple(a(s, 1)-a(s, 0) for s in range(2))
F = (f, (-f[1], f[0]))
norm2 = sum(z*z for z in f)


def rows():
    hp = defaultdict(list)
    for s in range(2):
        for y in range(2):
            hp[C, s].append(((y, W), -F[y][s], 2))
        for x in range(2):
            hp[s, x].append(((W, 1-x), -b(s, x), -3))
        hp[s, 1].append(((W, 1), F[1][s], -3))
    hp[1, C].append(((C, W), 2, 3))
    hp[C, 1].append(((W, 1), 1, -2))
    for d in (1, C):
        hp[C, d].append(((W, W), 1, 2))
    return hp


def triples(word):
    L = len(word)
    for i in range(L):
        yield i, word[i], word[(i+1) % L], word[(i+2) % L]


def low(word):
    return all(not ((x == C and z == C) or
                    (x == 1 and y == C and z == C) or
                    (x == C and y == C and z == 1))
               for _, x, y, z in triples(word))


def walls(word):
    return tuple(i for i, x in enumerate(word) if x == word[i-1] == C)


def check(L):
    words = tuple(product(range(3), repeat=L))
    P = set(filter(low, words))
    table = rows()
    inv = defaultdict(list)
    forward = defaultdict(list)
    for u in words:
        for i, x, y, z in triples(u):
            for pair, val, p in table[x, y]:
                q = change(u, i, *pair)
                den = q.count(W) + sum({j, q[k-1]} == {C, W} for k, j in enumerate(q))
                assert 12 % den == 0
                forward[u].append((q, val, p))
                inv[q].append((u, val*(12//den), p))
    count = 0
    # We compare the high forms on every word. Prove the kernel by
    # propagating zero-amplitude constraints in the translated T rows.
    forced = set()
    equal = []
    for u in words:
        diff = defaultdict(int)
        for q, val, p in forward[u]:
            for v, vval, vp in inv[q]:
                diff[v, p+vp] -= val*vval
        for i, x, y, z in triples(u):
            # Physical single-bond counterterms
            if x == C and y < C:
                diff[u, 4] += 12*norm2
            if (x, y) == (1, C):
                diff[u, 6] += 24
            if x == C and y in (1, C):
                for d in (1, C):
                    diff[change(u, i, C, d), 4] += 6
            # Subtract the predicted contact forms
            if x == C and y < C and z == C:
                diff[u, 4] -= 6*norm2
                forced.add(u)
            if (x, y, z) == (1, C, C):
                diff[u, 6] -= 8
                forced.add(u)
            if x == C and y in (1, C):
                k = int(u[i-1] == C) + int(z == C)
                if k:
                    for d in (1, C):
                        diff[change(u, i, C, d), 4] -= 6-12//(2+k)
                    equal.append((u, change(u, i, C, 3-y)))
            # Add the direct hop and subtract the desired compressed action
            if x == C and y < C:
                diff[change(u, i, 0, C), 0] += 12*a(y, 0)
            if (x, y) == (0, C):
                for s in range(2):
                    diff[change(u, i, C, s), 0] += 12*a(s, 0)
            if x == C and y < C and z < C:
                diff[change(u, i, 0, C, z), 0] -= 12*a(y, z)
                diff[change(u, i, 1, C, 1-z), 0] -= 12*b(y, z)
            if x < C and y == C and z < C:
                for s in range(2):
                    diff[change(u, i, C, s, z ^ x), 0] -= 12*(a(s, z) if x == 0 else b(s, 1-z))
        for (v, p), e in diff.items():
            if not e or p < 0:
                continue
            if p == 1:
                assert not (u in P and v in P)
                count += 1
            elif p == 0:
                assert not (u in P and v in P)
            else:
                raise AssertionError((u, v, p, e))
        if u in P:
            for i, x, y, z in triples(u):
                if x == C and y < C and z < C:
                    for bit in range(2):
                        v = change(u, i, bit, C, z ^ bit)
                        if v in P:
                            assert walls(v) == walls(u)
    for _ in range(3):
        for u, v in equal:
            if u in forced:
                forced.add(v)
    assert forced == set(words)-P
    assert all(u in forced and v in forced for u, v in equal)
    print(L, len(words), len(P), sum(bool(walls(u)) for u in P), count)


if __name__ == '__main__':
    print("L inputs low with_wall half_power_entries")
    for length in range(5, 9):
        check(length)
