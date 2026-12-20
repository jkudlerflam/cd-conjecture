"""Exact local tests for a shared six-bit penalty. Python 3, no dependencies."""
from itertools import product

DATA = ('000', '001', '100', '101', '111')
WORDS = tuple(x+'01' for x in DATA)
PHASE = tuple({(x+y)[i:i+6] for x, y in product(WORDS, repeat=2)}
              for i in range(5))
GOOD = set.union(*PHASE)
RAISED = {'000101', '011100'}
SOURCE = '11010'
TARGET = '11100'


def windows(word, r=6):
    return [word[i:i+r] for i in range(len(word)-r+1)]


def cost(word):
    return sum(0 if v in GOOD else 3 if v in RAISED else 1
               for v in windows(word))


def check():
    assert sum(map(len, PHASE)) == len(GOOD) == 39
    assert RAISED.isdisjoint(GOOD)
    seven = {(x+y+z)[i:i+7] for x, y, z in product(WORDS, repeat=3) for i in range(5)}
    joins = {x+y[-1] for x, y in product(GOOD, repeat=2) if x[1:] == y[:-1]}
    switches = joins - seven
    assert switches == {a+SOURCE+a for a in '01'}
    assert all(TARGET not in e for e in GOOD)
    assert all(TARGET[i:] != TARGET[:-i] for i in range(1, 5))
    print('phase sizes', list(map(len, PHASE)), 'switches', sorted(switches))
    counts = [0, 0]
    for bits in product('01', repeat=10):
        x, y = ''.join(bits[:5]), ''.join(bits[5:])
        if x[-1] == y[0] or cost(x+SOURCE+y):
            continue
        z = x+TARGET+y
        assert cost(z) == 7
        assert windows(z, 5).count(TARGET) == 1
        counts[int(x[-1])] += 1
    assert counts == [25, 12]
    print('clean firing neighbourhoods', counts, 'common cost', 7)


if __name__ == '__main__':
    check()
