"""Six-letter nearest-neighbour recorded source. All words are physical."""
import numpy as np

LETTERS = '01ABPQ'
BITS = '01'
C = 'AB'
SOFT = {'QP', 'P0', 'P1'}
OK = ({a+b for a in '01AB' for b in '01ABQ'} |
      {'AP', 'PP', 'PB', 'Q0', 'Q1'})
HARD = {a+b for a in LETTERS for b in LETTERS} - SOFT - OK


def flip(bit):
    return '01'[1-int(bit)]


def marker(t, eta, nu):
    return (1+t**6+t**8-(4.5+2*eta)*t**12+(1+nu)*t**14)/2


def onsite(x, price=.5):
    return 3*(x in C)+2*(x == 'Q')+price*(x == 'P')


def interaction(ab, eta):
    a, b = ab
    return -3*(ab in ('AP', 'PB'))+eta*((a in C and b in C)+2*(a in C and b == 'Q'))


def transitions(g):
    """Input, output, coefficient before t power, power, name. Add adjoints."""
    yield 'PP', 'QP', 1, -6, 'v'
    yield 'AP', 'BQ', 1, -3, 'b'
    yield 'PP', 'P1', 1, -2, 'p'
    yield 'PB', '0A', 1, 1, 'u'
    for d in BITS:
        for s in C:
            yield s+d, d+s, (1 if s+d == 'A1' else -1), 0, 'walk'
        yield 'A'+d, 'B'+flip(d), g, 0, 'read'
    yield 'BA', 'BB', g, 0, 'left'
    yield 'AA', 'BA', 1j*g, 0, 'right'
    for d in BITS:
        yield '0'+d, '1'+flip(d), -1j*g**4*(-1)**int(d), 14, 'beta'


def bond(t, g, eta, nu):
    pairs = [a+b for a in LETTERS for b in LETTERS]
    price = marker(t, eta, nu)
    h = np.zeros((36, 36), complex)
    for j, ab in enumerate(pairs):
        h[j, j] = (.5*sum(onsite(x, price) for x in ab)+interaction(ab, eta)
                   + (ab in SOFT)*t**-12+(ab in HARD)*t**-36)
    for ab, cd, coeff, power, _ in transitions(g):
        i, j = pairs.index(ab), pairs.index(cd)
        assert not h[i, j] and i != j
        h[j, i] = coeff*t**power
        h[i, j] = h[j, i].conjugate()
    return h
