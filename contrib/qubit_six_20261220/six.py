"""Local data for the six-qubit bond. Strings and tuple indices are zero based."""
from itertools import product
from pathlib import Path

DATA = ('000', '001', '100', '101', '111')
WORDS = tuple(x+'01' for x in DATA)
PHASE = tuple({(x+y)[i:i+6] for x, y in product(WORDS, repeat=2)}
              for i in range(5))
GOOD = set.union(*PHASE)
PAIRS = tuple(x+'01'+y for x, y in product(DATA, repeat=2))
LISTS = tuple(tuple(sorted(phase)) for phase in PHASE[:3])
SOURCE, TARGET = '11010', '11100'
CHEAP = '011011'
TWICE = {'100100', '110011', '111001'}
TRIPLE = '000101'


def weight(z):
    if z in GOOD or z == CHEAP:
        return 0
    if z in TWICE:
        return 2
    return 3 if z == TRIPLE else 1


def windows(x, k=6):
    return [x[i:i+k] for i in range(len(x)-k+1)]


def cost(x):
    return sum(map(weight, windows(x)))


def clean(x):
    return all(z in GOOD for z in windows(x))


def read_moves(path=Path(__file__).with_name('point.txt')):
    moves, numerators = [], []
    for line in path.read_text().splitlines():
        if line and not line.startswith('#'):
            j, source, target, a = line.split()
            moves.append((int(j), source, target))
            numerators.append(int(a))
    return moves, numerators


def action(move):
    j, source, target = move
    for k, u in enumerate(PAIRS):
        if u[j:j+6] == source:
            yield k, u[:j]+target+u[j+6:]


def channels(moves):
    """Output pattern -> list of (logical input, amplitude index)."""
    rows = {}
    for a, move in enumerate(moves):
        for k, word in action(move):
            rows.setdefault(word, []).append((k, a))
    return rows


def direct():
    """Independent upper-triangular entries and their logical upper positions."""
    basis = {}
    for j, words in enumerate(LISTS):
        for k, x in enumerate(words):
            for y in words[k:]:
                pairs = [(p, PAIRS.index(t)) for p, t in action((j, x, y)) if t in PAIRS]
                assert all((p == q if x == y else p < q) for p, q in pairs)
                v = sum(1 << (25*p+q) for p, q in pairs)
                while v and v.bit_length() in basis:
                    v ^= basis[v.bit_length()]
                if v:
                    basis[v.bit_length()] = v
                    yield (j, x, y), pairs
