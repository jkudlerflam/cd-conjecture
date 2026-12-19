"""The qutrit bond on three consecutive sites. Physical names 0,1,C."""
from fractions import Fraction as F
from itertools import product

import numpy as np

ABC = '01C'
WORDS = [''.join(a) for a in product(ABC, repeat=3)]


def green(m, a=3):
    v = F(0)
    for _ in range(m):
        v = 1/(a-v)
    return v


def controls(n, a=3):
    assert n >= 1
    r = (green(n+2, a)-green(n, a))/2
    return green(n+1, a)-(n+5)*r, r


def operators():
    q, mass, count, walk, source = np.zeros((5, 27, 27))
    for i, abc in enumerate(WORDS):
        a, b, c = abc
        q[i, i] = int(abc in ('CCC', 'CC0', '1CC'))
        mass[i, i] = 3*(int(a == 'C')-2*int(a+b == 'CC'))
        count[i, i] = int(a+b == 'CC')
        if abc == 'C10':
            j = WORDS.index('C1C')
            source[i, j] = source[j, i] = 1
        for k, x in [(0, c), (1, a)]:
            if abc[k] == 'C' and abc[k+1] != 'C':
                j = WORDS.index(abc[:k]+abc[k+1]+abc[k]+abc[k+2:])
                sign = 1 if abc[k+1] == '0' else -1
                walk[i, j] = walk[j, i] = -sign*(.5-int(x == 'C'))
    return q, mass, count, walk, source


def bond(n, t, a=3):
    q, mass, count, walk, source = operators()
    nu, _ = controls(n, a)
    return t**-2*q+float(a)/3*mass+walk+t*source+t*t*float(nu)*count
