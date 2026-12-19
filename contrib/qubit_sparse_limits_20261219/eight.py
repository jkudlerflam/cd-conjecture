"""Hermitian range-eight qubit compiler for the sparse seven- and eight-state bonds."""
from itertools import product
from pathlib import Path
import sys
import numpy as np

from families import cases

PAYLOAD = dict(zip('01ABXY', ('000', '100', '010', '001', '011', '101')))
PAYLOAD.update(W='111', P='110', Q='111')
TAG = '01'


def compile_bond(h, D):
    """Return the complete single 256 by 256 qubit term including its scalar.

    h has the original letter order. D is the excess energy of an express
    head. The required common diagonal and inert-pair identities are checked.
    """
    d = {49: 7, 64: 8}[len(h)]
    alphabet = list(cases())[d-7][0]
    pairs = list(product(alphabet, repeat=2))
    fields = np.array([D*(1+PAYLOAD[x].count('1')) for x in alphabet])
    c = h[2*d+2, 2*d+2].real - 2*D
    gate = h - np.diag(c + (np.repeat(fields, d)+np.tile(fields, d))/2)
    assert np.allclose(h, h.conj().T, rtol=0, atol=1e-10)
    for i, (a, b) in enumerate(pairs):
        if {a, b} <= set('AX') or {a, b} <= set('BY'):
            assert np.max(abs(gate[:, i])) < 1e-10
    indices = [int(PAYLOAD[a]+TAG+PAYLOAD[b], 2) for a, b in pairs]
    out = np.diag([D*int(i >= 128)+c/5 for i in range(256)]).astype(complex)
    out[np.ix_(indices, indices)] += gate
    return out


def check_words(letters):
    payloads = {a: PAYLOAD[a] for a in letters}
    gates = {s+TAG+t: a+b for a, s in payloads.items()
             for b, t in payloads.items()}
    assert len(gates) == len(letters)**2
    for offset, expected in enumerate(('', '', 'BY', 'AX', ''), 0):
        observed = set()
        for a, b, c in product(letters, repeat=3):
            text = TAG.join(map(payloads.get, (a, b, c)))
            v = text[offset:offset+8]
            if offset == 0:
                assert gates[v] == a+b
            elif v in gates:
                observed.add(gates[v])
        assert observed == {x+y for x in expected for y in expected}


def act(ket, alphabet, width, term):
    """Sum translates, including wrapping windows. Use sparse basis columns."""
    result = {}
    for pos in range(len(ket)):
        text = ket[pos:]+ket[:pos]
        col = 0
        for a in text[:width]:
            col = col*len(alphabet)+alphabet.index(a)
        for i in np.flatnonzero(term[:, col]):
            v = int(i)
            chars = []
            for _ in range(width):
                v, digit = divmod(v, len(alphabet))
                chars.append(alphabet[digit])
            new = ''.join(chars[::-1])+text[width:]
            dst = new[-pos:]+new[:-pos] if pos else new
            result[dst] = result.get(dst, 0)+term[i, col]
    return result


def check_bond(letters, base, h, D, exchange):
    d = len(letters)
    pairs = [''.join(k) for k in product(letters, repeat=2)]
    rules = set(base + [('01', '10')] if exchange else base)
    actual = {(pairs[i], pairs[j]) for i, j in zip(*h.nonzero()) if i != j}
    assert actual == rules | {(y, x) for x, y in rules}
    q = compile_bond(h, D)
    assert np.max(abs(q-q.conj().T)) == 0

    def enc(seq):
        return ''.join(PAYLOAD[a]+TAG for a in seq)

    worst = 0
    for seq in product(letters, repeat=3):
        ket = ''.join(seq)
        goal = {enc(k): v for k, v in act(ket, letters, 2, h).items()}
        new = act(enc(ket), '01', 8, q)
        worst = max(worst, max(abs(new.get(a, 0)-goal.get(a, 0))
                               for a in goal.keys() | new.keys()))
    assert worst < 1e-10
    print(d, 'exchange', exchange, 'columns', d**3, 'max error', worst)


if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                           'qubit_range_shrink_20261211' / 'families'))
    import bonds
    D = 16
    for letters, _, base in cases():
        check_words(letters)
        for exchange in (True, False):
            kw = dict(D=D, U=128, w=.25, lam=.125, g=.25, weak=.0625,
                      chi=int(exchange))
            h = (bonds.d7_chiral(**kw) if len(letters) == 7
                 else bonds.d8_chiral(**kw))
            check_bond(letters, base, h, D, exchange)
