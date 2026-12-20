"""Finite checks for the four-state alignment on five consecutive qubits."""
from itertools import product

WORDS = tuple(''.join(q)+'001' for q in product('01', repeat=2))
PHASE = tuple({(x+y)[j:j+5] for x, y in product(WORDS, repeat=2)} for j in range(5))
GOOD = set.union(*PHASE)
UNUSED = {''.join(q) for q in product('01', repeat=5)} - GOOD
TOP = '10110'
FIRST = {'01011', '11011', '10111'}
SECOND = '01111'
REST = UNUSED-FIRST-{TOP, SECOND}
MOVES = (('10100', '01011', 1), ('11100', '11011', 1), ('10000', SECOND, 2))


def windows(bits):
    return [bits[i:i+5] for i in range(len(bits)-4)]


def check():
    assert sum(map(len, PHASE)) == len(GOOD) == 20
    assert len(REST) == 7
    valid = {(x+y)[j:j+6] for x, y in product(WORDS, repeat=2) for j in range(5)}
    joined = {x+y[-1] for x, y in product(GOOD, repeat=2) if x[1:] == y[:-1]}
    assert joined-valid == {a+v+b for v in ('0100', '1100', '1000') for a, b in ('01', '10')}
    print('phase sizes', list(map(len, PHASE)), 'switches', sorted(joined-valid))
    for source, target, level in MOVES:
        counts = [0, 0]
        for sides in product('01', repeat=8):
            x, y = ''.join(sides[:4]), ''.join(sides[4:])
            if set(windows(x+source+y))-GOOD:
                continue
            out = windows(x+target+y)
            if level == 1:
                match = y[0] == '1'
                if match:
                    assert TOP not in out
                    assert sum(t in FIRST for t in out) == 2
                    assert [t for t in out if t in FIRST-{'10111'}] == [target]
                    assert out.count('10111') == 1
                else:
                    assert TOP in out
            else:
                match = x[-1] == '0'
                if match:
                    assert TOP not in out and FIRST.isdisjoint(out)
                    assert out.count(SECOND) == 1
                else:
                    assert not FIRST.isdisjoint(out) or TOP in out
            counts[int(match)] += 1
        print(source, target, 'filtered', counts[0], 'retained', counts[1])
        assert min(counts) > 0


if __name__ == '__main__':
    check()
