"""Literal range-eight qubit jets and full Schur comparison, no particle truncation."""
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'qubit_resonance_hierarchy_20261116'))
from model import coefficients, maxabs, schur_series


# (input pair, output pair, intermediate, adjacency cost)
channels = [
    ((2, 7), (-1, 6), (0, 1, 2, 3, 4), 4),
    ((-1, 4), (0, 7), (0, 1, 2, 3, 4, 5, 6), 6),
    ((1, 7), (-1, 5), (0, 1, 3, 4, 5), 3),
]


def rule(length, pair, dest):
    """Sum of translates of |dest><pair| with eight-site windows."""
    start = -1 if -1 in pair else 0
    assert all(start <= j <= start+7 for j in pair+dest)
    words = np.arange(1 << length)
    cols = []
    rows = []
    for x in range(length):
        def mask(t):
            return sum(1 << ((i+x) % length) for i in t)
        window = mask(range(start, start+8))
        source = mask(pair)
        old = words[words & window == source]
        cols.append(old)
        rows.append(old ^ source ^ mask(dest))
    rows = np.concatenate(rows)
    return sparse.coo_matrix((np.ones(len(rows)), (rows, np.concatenate(cols))),
                             shape=(len(words), len(words))).tocsr()


def jets(length, rates):
    cubic, sixth = 0, 0
    for k, ((left, right, tag, energy), rate) in enumerate(zip(channels, rates)):
        for pair, amplitude in [(left, 1.), (right, energy*np.conj(rate))]:
            leg = amplitude * rule(length, pair, tag)
            cubic += leg + leg.getH()
            sixth += abs(amplitude)**2 / energy * rule(length, pair, pair)
            if k == 2:
                mixed = amplitude * rule(length, pair, (0, 4))
                sixth -= mixed + mixed.getH()
    return cubic, sixth


def reduce_chain(h):
    words = np.arange(h[0].shape[0])
    for stage in range(3):
        diag = h[0].diagonal().real
        assert maxabs(h[0]-sparse.diags(diag)) < 1e-9
        keep = np.flatnonzero(abs(diag) < 1e-8)
        words = words[keep]
        h = schur_series(h, keep)
        assert maxabs(h[1]) < 1e-9
        h = h[2:]
    return words, h[0]


def check(length):
    rates = [0.75, -0.375+0.5j, 1.25-0.25j]
    bare = coefficients(length, 1., order=6)
    words, base = reduce_chain(bare[:])
    cubic, sixth = jets(length, rates)
    bare[3] = bare[3]+cubic
    bare[6] = bare[6]+sixth
    actual, block = reduce_chain(bare)
    assert np.array_equal(actual, words)
    lookup = {int(word): idx for idx, word in enumerate(words)}
    target = np.zeros(block.shape, complex)
    for idx, word in enumerate(words):
        for x in range(length):
            def bits(t):
                return sum(1 << ((x+j) % length) for j in t)
            for (a, b, _, _), rate in zip(channels, rates):
                if word & bits(a) != bits(a) or word & bits(b):
                    continue
                j = lookup.get(int(word) ^ bits(a) ^ bits(b))
                if j is not None:
                    target[j, idx] -= rate
                    target[idx, j] -= np.conj(rate)
    err = np.max(np.abs((block-base).toarray()-target))
    print(length, len(words), np.count_nonzero(target), err, flush=True)
    assert err < 1e-10


if __name__ == "__main__":
    for n in (12, 14, 16):
        check(n)
