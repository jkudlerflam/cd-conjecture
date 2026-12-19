"""Direct high-space Neumann paths from each trial word, with no tape gauge."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from model import C, LETTERS, OK, SOFT, HARD, transitions, onsite, interaction, bond
import numpy as np

ETA, G, NU = 1/16, 1/8, 3/8
RULES = defaultdict(list)
for a, b, z, k, name in transitions(G):
    RULES[a].append((b, z, k, name))
    RULES[b].append((a, complex(z).conjugate(), k, name))


def pairs(w):
    return [x+y for x, y in zip(w, w[1:]+w[0])]


@lru_cache(maxsize=30000)
def penalty(w):
    p = pairs(w)
    if any(x in HARD for x in p):
        return -1
    return sum(x in SOFT for x in p)


def code(w):
    p = pairs(w)
    return ('Q' not in w and penalty(w) == 0 and
            w.count('P') == 2*p.count('AP') == 2*p.count('PP') and
            sum(x in C for x in w) == 2*p.count('AP') and 'BA' not in p and
            all((w[i-1]=='P') != (w[(i+1)%len(w)]=='P')
                for i, x in enumerate(w) if x == 'P'))


def moves(w):
    d = sum(map(onsite, w))
    for j, ab in enumerate(pairs(w)):
        d += interaction(ab, ETA)
        for cd, z, k, name in RULES[ab]:
            y = (w[:j]+cd+w[j+2:] if j < len(w)-1 else cd[1]+w[1:j]+cd[0])
            yield y, z, k, name
    yield w, d, 0, 'diag'


def check(w):
    assert code(w)
    result = defaultdict(complex)
    counter = 0
    def visit(x, a, k, depth):
        nonlocal counter
        for y, z, j, _ in moves(x):
            p = k+j
            if p > 14:
                continue
            d = penalty(y)
            if d < 0:
                continue
            if d == 0:
                if p <= 7 or code(y):
                    result[y, p] += a*z
                    counter += 1
            elif p+6 <= 14 and depth < 3:
                visit(y, -a*z/d, p+12, depth+1)
    visit(w, 1, 0, 0)
    m = w.count('P')//2
    for k, z in [(6, 1), (8, 1), (12, -4.5-2*ETA), (14, 1+NU)]:
        result[w, k] += m*z

    # Compare the predicted scalar and the direct beta term.
    result[w, 14] -= NU*m
    for y, z, j, name in moves(w):
        if name == 'beta':
            result[y, 14] -= z
    for j in range(len(w)):
        end = w[j:]+w[:j]
        if end.startswith('APPB'):
            for tag in ('AQ0A', 'BQ1B'):
                y = tag+end[4:]
                y = y[-j:]+y[:-j] if j else y
                result[y, 7] += 1
    for (y, k), val in result.items():
        assert abs(val) < 1e-12, (w, y, k, val)
    return counter


if __name__ == '__main__':
    assert len(OK) == 25 and len(SOFT) == 3 and len(HARD) == 8
    h = bond(.5, G, ETA, NU)
    assert np.array_equal(h, h.conj().T)
    print('matrix shape', h.shape, 'directed entries', np.count_nonzero(h-np.diag(h.diagonal())))
    for gaps in [(), (1,), (2,), (3,), (1, 1), (1, 2), (2, 2), (1, 2, 1), (2, 2, 2)]:
        cases = total = 0
        for tape in product('01', repeat=sum(gaps) if gaps else 6):
            it = iter(tape)
            w = ''.join('APPB'+''.join(next(it) for _ in range(d)) for d in gaps) or ''.join(tape)
            for j in [0, 2]:
                total += check(w[j:]+w[:j])
                cases += 1
        print('gaps', gaps, 'columns', cases, 'contributions', total)
