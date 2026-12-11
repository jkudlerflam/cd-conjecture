"""Sufficient condition (gated construction, no gap claimed) for an exact codeword compiler in class C_inv.

SYNC(W, r, o): with windows of length r starting o bits before a word start, the set of r-bit contents of
aligned windows of legal strings is disjoint from the set of r-bit contents of windows at every other phase,
and the aligned window covers the data positions of two consecutive words (o >= 0 after normalisation,
r >= o + l + spread).  Then Q = sum_{y aligned} sum_{a',b'} h(ab->a'b') |y[a->a',b->b']><y| gives
H_L V_0 subset V_0 and H_L|V_0 = parent ring Hamiltonian exactly (proof in README).
"""
import itertools, sys
from common import concat, spread, normalize


def windows_by_phase(W, r):
    l = len(W[0]); d = len(W)
    nw = (r + l - 1) // l + 1  # enough words to cover any window of length r
    ph = [set() for _ in range(l)]
    for seq in itertools.product(range(d), repeat=nw):
        s = concat(seq, W)
        for phi in range(l):
            ph[phi].add(s[phi:phi + r])
    return ph


def sync_ok(W, r):
    """Return list of offsets o that work (window starts o bits before word start, i.e. phase (l-o)%l)."""
    l = len(W[0]); sp, D = spread(W)
    if min(D) != 0:
        raise ValueError('normalize first')
    ph = windows_by_phase(W, r)
    good = []
    for o in range(0, r - l - sp + 1):
        phi = (-o) % l
        others = set().union(*[ph[q] for q in range(l) if q != phi])
        if not (ph[phi] & others):
            good.append(o)
    return good
