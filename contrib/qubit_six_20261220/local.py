"""Exhaustive finite checks for the six-qubit reduction. No external dependencies."""
from itertools import product
from six import (GOOD, PHASE, PAIRS, WORDS, TARGET, SOURCE, CHEAP, TWICE, TRIPLE,
                 windows, weight, cost, clean, read_moves, channels, direct)


def bits(n):
    return [''.join(q) for q in product('01', repeat=n)]


def check(moves):
    assert sum(map(len, PHASE)) == len(GOOD) == 39
    assert not GOOD.intersection({TRIPLE, CHEAP} | TWICE)
    assert all(PHASE[j] == {p[j:j+6] for p in PAIRS} for j in range(3))
    seven = {(x+y+z)[j:j+7] for x, y, z in product(WORDS, repeat=3) for j in range(5)}
    joins = {x+y[-1] for x, y in product(GOOD, repeat=2) if x[1:] == y[:-1]}
    assert joins - seven == {a+SOURCE+a for a in '01'}
    assert all(TARGET not in x for x in bits(6) if not weight(x))
    assert all(TARGET[i:] != TARGET[:-i] for i in range(1, 5))
    # Each directed alignment move raises the marker count by exactly one.
    assert all(SOURCE[i:] != TARGET[:-i] and TARGET[i:] != SOURCE[:-i]
               for i in range(1, 5))
    print('phases', list(map(len, PHASE)), 'wrong joins', sorted(joins-seven))
    assert len(set(moves)) == len(moves)
    by_target = {}
    for j, x, z in moves:
        assert j in range(3) and x in PHASE[j] and z in bits(6) and weight(z)
        assert z[3-j:5-j] != '01'
        by_target.setdefault(z, set()).add(x)
    # Surround the changed five bits by ten on both sides. Every six-bit
    # return window must itself be illegal, hence begin in the range 5..14.
    lhs = [x for x in bits(10) if clean(x+SOURCE)]
    rhs = [y for y in bits(10) if clean(SOURCE+y)]
    num = 0
    for x, y in product(lhs, rhs):
        if x[-1] == y[0]:
            continue
        assert clean(x+SOURCE+y)
        out = x+TARGET+y
        assert cost(out) == 7 and windows(out, 5).count(TARGET) == 1
        for t, z in enumerate(windows(out)):
            if z in by_target:
                assert 5 <= t <= 14
                for u in by_target[z]:
                    assert not clean(out[:t]+u+out[t+6:])
        num += 1
    print('alignment checks', num, 'all cost 7, no mixed return')
    rows = channels(moves)
    charges = {}
    for s, incidences in rows.items():
        assert len(s) == 8 and s[3:5] != '01'
        amounts = {cost(x+s+'01'+y) for x, y in product(WORDS, repeat=2)}
        assert len(amounts) == 1
        q = amounts.pop()
        assert 1 <= q <= 11
        charges[s] = q
        for k in range(25):
            assert sum(i == k for i, a in incidences) <= 3
    assert len(rows) <= 90
    print('moves', len(moves), 'emitted strings', len(rows),
          'costs', sorted(set(charges.values())))
    terms = list(direct())
    assert len(terms) == 113 and sum(x != y for (j, x, y), v in terms) == 96
    print('direct controls 17 diagonal and 96 complex')
    return charges


if __name__ == '__main__':
    check(read_moves()[0])
