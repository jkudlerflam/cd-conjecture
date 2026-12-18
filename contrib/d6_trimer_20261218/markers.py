"""Enumerate neutral words with all data zero. The carrier and marker support is bit blind."""
from collections import defaultdict
from itertools import product
from bond import A, B, X, W, HEADS, Controls, terms
import numpy as np

P = Controls(.75, 3., .25, .5)
T = terms(P)


def moves(word, j, key):
    m = len(word)
    i, j = j % m, (j+1) % m
    v = T[key][:, :, word[i], word[j]]
    for a, b in zip(*np.nonzero(v)):
        new = list(word)
        new[i], new[j] = a, b
        yield tuple(new), v[a, b]


def check(m):
    count = 0
    triples, escapes = defaultdict(set), defaultdict(list)
    for word in product((0, W), repeat=m):
        if word.count(W) < 6:
            continue
        count += 1
        rot = word+word
        pairs = [i for i in range(m) if rot[i:i+2] == (W, W)]
        starts = [i for i in range(m) if word[i] == W and word[i-1] == 0]
        runs = [(i, next(j for j in range(1, m) if rot[i+j] == 0)) for i in starts]
        expected = {}
        for i, k in runs:
            if k >= 3:
                expected[(i, X, B)] = P.xi
                expected[((i+k-3) % m, B, A)] = 1j
        found = {}
        dimer = 0.
        total = 0
        for i in pairs:
            (high, amp), = moves(word, i, 'emit')
            assert amp == 1
            total += sum(T['penalty'][a,b,a,b].real
                         for a, b in zip(high, high[1:]+high[:1]))
            for j, key in product((i-1, i+1), ('bridge', 'walk', 'read', 'switch')):
                for y, value in moves(high, j, key):
                    if any(T[c][a,b,a,b] for a,b in zip(y, y[1:]+y[:1])
                           for c in ('CC', 'penalty')):
                        continue
                    data = tuple(v for v in y if v)
                    occupied = [k for k, v in enumerate(data) if v in HEADS]
                    diff = occupied[1]-occupied[0]
                    dist = min(diff, len(data)-diff)
                    if dist == 1:
                        assert key == 'walk'
                        escapes[y].append((word, i))
                        dimer += abs(value)**2
                        continue
                    assert dist == 2 and key == 'bridge'
                    left = j % m if j == i-1 else i
                    a, b = y[left], y[(left+2) % m]
                    found[(left, a, b)] = value
                    marker = (left+1) % m
                    mask = tuple(v == W for v in y)
                    triples[(mask, marker)].add(word)
                    # A single carrier crossing a marker cannot leave distance 2.
                    for p in occupied:
                        for step in (-1, 1):
                            q = (p+step) % len(data)
                            if data[q] == W:
                                other = sum(occupied)-p
                                assert (q-other) % len(data) not in (2, len(data)-2)
        assert expected == found
        # A hop through a one-bit gap can still be penalized at the next marker.
        assert dimer <= (P.w**2+P.R**2)*sum(k == 2 for _, k in runs)
        assert word.count(W)-2*len(pairs)+total/2 == sum(k == 1 for _, k in runs)
    assert all(len(s) == 1 for s in triples.values())
    assert all(len(s) <= 2 for s in escapes.values())
    return count, len(triples), len(escapes)


if __name__ == '__main__':
    for m in range(6, 14):
        print('L, masks, junction outputs, dimer outputs:', m, *check(m))
