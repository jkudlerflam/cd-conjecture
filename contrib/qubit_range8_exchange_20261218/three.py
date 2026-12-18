"""Literal period-three range-eight exchanges plus cancellation of the gap-8 cost."""
import numpy as np
from scipy import sparse

from check import coefficients, reduce_chain

# (two arms and their starts, tag, D, default pairs with coefficients)
channels = (
    ((((0, 5), 0), ((2, 9), 2)), (2, 3, 4, 6, 7), 3,
     (((2, 7), -1), ((3, 6), 1), ((4, 7), -1))),
    ((((4, 9), 2), ((0, 7), 0)), (3, 4, 5, 6, 7), 4,
     (((3, 6), 1), ((4, 7), -1))),
)


def rule(length, start, width, pair, dest):
    assert all(start <= j < start+width for j in pair+dest)
    words = np.arange(1 << length)
    cols, rows = [], []
    for x in range(length):
        def bits(t):
            return sum(1 << ((x+j) % length) for j in t)
        window = bits(range(start, start+width))
        old = words[words & window == bits(pair)]
        cols.append(old)
        rows.append(old ^ bits(pair) ^ bits(dest))
    rows = np.concatenate(rows)
    return sparse.coo_matrix((np.ones(len(rows)), (rows, np.concatenate(cols))),
                             shape=(len(words), len(words))).tocsr()


def add_jets(length, series, rates, strength):
    # A single seven-site 1110111 and the start of a run of >=7 ones.
    for width, tag, reward in [(7, (0, 1, 2, 4, 5, 6), 1), (8, tuple(range(1, 8)), 2)]:
        series[0] = series[0]-reward*rule(length, 0, width, tag, tag)
    for (arms, tag, cost, default), rate in zip(channels, rates):
        for (pair, start), z in zip(arms, (1., cost*np.conj(rate))):
            leg = z*rule(length, start, 8, pair, tag)
            series[3] = series[3]+leg+leg.getH()
            series[6] = series[6]+abs(z)**2 / cost*rule(length, start, 8, pair, pair)
            for contact, coeff in default:
                mixed = coeff*z*rule(length, start, 8, pair, contact)
                series[6] = series[6]-mixed-mixed.getH()
    short = rates[2]*rule(length, -1, 8, (0, 5), (-1, 6))
    series[6] = series[6]-short-short.getH()
    extra = strength*rule(length, 0, 8, (0,), tuple(range(2, 8)))
    series[3] = series[3]+extra+extra.getH()
    series[6] = series[6]+strength**2/5*rule(length, 0, 8, (0,), (0,))


def check(length):
    rates = [0.75, -0.375+0.5j, 1.25-0.25j]
    strength = np.sqrt(160)
    bare = coefficients(length, 3., order=6)
    words, base = reduce_chain(bare[:])
    add_jets(length, bare, rates, strength)
    actual, block = reduce_chain(bare)
    assert np.array_equal(actual, words)
    lookup = {int(word): idx for idx, word in enumerate(words)}
    target = np.zeros(block.shape, complex)
    for idx, word in enumerate(words):
        for x in range(length):
            def bits(t):
                return sum(1 << ((x+j) % length) for j in t)
            if word & bits(range(9)) == bits((0, 8)):
                target[idx, idx] -= strength**2/20
            if word & bits((0, 5)) != bits((0, 5)):
                continue
            for dest, rate in zip([(2, 9), (-4, 3), (-1, 6)], rates):
                if word & bits(dest):
                    continue
                j = lookup.get(int(word) ^ bits((0, 5)) ^ bits(dest))
                if j is not None:
                    target[j, idx] -= rate
                    target[idx, j] -= np.conj(rate)
    diff = (block-base).toarray()-target
    err = np.max(np.abs(diff))
    print(length, len(words), np.count_nonzero(target), err, flush=True)
    if err > 1e-9:
        for i, j in np.argwhere(abs(diff) > 1e-9)[:12]:
            print(bin(words[i]), bin(words[j]), diff[i, j], flush=True)
    assert err < 1e-9


if __name__ == "__main__":
    for n in (12, 15, 16):
        check(n)
