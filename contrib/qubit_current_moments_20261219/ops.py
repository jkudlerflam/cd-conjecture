"""Centred four-term qubit observables and physical real-time derivatives."""
from collections import defaultdict

P = 'IXYZ'


def word(i, paulis):
    assert -2 <= i <= 3-len(paulis)
    return 'I'*(2+i) + paulis + 'I'*(3-i-len(paulis))


def product(a, b):
    if a == b:
        return 1, 'I'
    if 'I' in (a, b):
        return 1, max(a, b)
    i, j = P.index(a), P.index(b)
    return (1j if (j-i) % 3 == 1 else -1j), P[6-i-j]


def add(*ops):
    out = defaultdict(float)
    for op in ops:
        for a, x in op.items():
            out[a] += x
    return {a: x for a, x in out.items() if abs(x) > 1e-13}


def bracket(a, b):
    """i[a,b]."""
    out = defaultdict(float)
    for x, g in a.items():
        for y, h in b.items():
            s, w = 2j*g*h, ''
            for p, q in zip(x, y):
                t, r = product(p, q)
                s *= t
                w += r
            out[w] += s.real
    return add(out)


def bond(i):
    return {word(i, 'XY'): 19/32, word(i, 'YX'): 13/32,
            word(i, 'ZZ'): 1., word(i, 'Z'): -1.783/2,
            word(i+1, 'Z'): -1.783/2}


def centred(ab, cd, distance=1, sign=-1):
    d = 1/(2*(3-distance))
    return {word(i, p+'I'*(distance-1)+q): s*d
            for i in range(-1, 2-distance)
            for (p, q), s in [(ab, 1), (cd, sign)]}


H = add(*(bond(i) for i in range(-2, 2)))
O = [{word(0, 'Z'): -.5}, centred('XY', 'YX'),
     centred('XX', 'YY', sign=1), centred('XY', 'YX', 2)]
E = {w: c/2 for w, c in add(bond(-1), bond(0)).items()}
J = bracket(bond(-1), bond(0))
NAMES = ['n', 'D1', 'K1', 'D2', 'dn', 'dD1', 'dK1', 'dD2', 'h', 'j']
OPS = O + [bracket(H, op) for op in O] + [E, J]
SIGNS = [1, 1, -1, -1, -1, -1, 1, 1, 1, -1]
for op, sig in zip(OPS, SIGNS):
    for w in op:
        assert len(w) == 5 and (w.count('X')+w.count('Y')) % 2 == 0
        assert (-1)**(w.count('Y') + sum(p in 'XY' for p in w[1::2])) == sig
