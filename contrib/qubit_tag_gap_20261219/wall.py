"""Range-eight gapped qubit term for the eight-state wall parent."""
from pathlib import Path
from itertools import product
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'qubit_sparse_limits_20261219'))
sys.path.insert(0, str(HERE.parent / 'qubit_range_shrink_20261211' / 'families'))
from eight import PAYLOAD, act
import bonds

ABC = '01ABXYPQ'
DATA = '01'
HEADS = 'ABXY'
TAG = '01'
READ = {PAYLOAD[a]: a for a in ABC}


def side(text, direction):
    """Seven bits, with one endpoint carrying the pivot. Return (gap, decoration)."""
    i = 0 if direction == 1 else 5
    if text[i:i+2] != TAG:
        return None
    for g in range(2, 6):
        j = i+g*direction
        if text[j:j+2] == TAG:
            return g, text[min(i, j)+2:max(i, j)]
    return 6, None  # at least six


def price(view, D, U, diag):
    if view is None:
        return 0
    gap, inside = view
    if gap == 2:
        return 1
    if gap == 3:
        return 1+D*int(inside)/2
    if gap == 5:
        return diag[READ[inside]]/2
    return U/2


def make_term(h, D, U, V=1):
    """The physical operator on eight consecutive qubits.

    The parent has the diagonal of full_bond with a=4, termination V,
    arbitrary wall and data prices, and the stated off-diagonal support.
    """
    pairs = [x+y for x, y in product(ABC, repeat=2)]
    diag = {b: h[i*9, i*9].real for i, b in enumerate(ABC)}
    assert np.array_equal([diag[x] for x in HEADS], [4, 4, 4+D, 4+D])
    gate = h - np.diag([(diag[x]+diag[y])/2 for x, y in pairs])
    assert np.allclose(np.diag(gate), [V*int(x == 'P' and y in 'XY')
                                      for x, y in pairs], rtol=0, atol=1e-12)
    v = np.zeros(256)
    for i in range(256):
        text = f'{i:08b}'
        v[i] = sum(price(side(text[:7], d), D, U, diag) for d in (-1, 1))
        v[i] += int(TAG not in text[:6])
    q = np.diag(v).astype(complex)
    index = [int(PAYLOAD[x]+TAG+PAYLOAD[y], 2) for x, y in pairs]
    q[np.ix_(index, index)] += gate
    return q


def edge_charges(h, g, lam, U):
    """Enumerate both pivots around a short gap, using literal incident rows."""
    pairs = [a+b for a, b in product(ABC, repeat=2)]
    budget = {}
    for j, xy in enumerate(pairs):
        ordinary, walk, large = 0., 0., 0
        for i in np.flatnonzero(h[:, j]):
            if i == j:
                continue
            t = pairs[i]
            if 'Q' in t+xy:
                assert ('Q' in xy) != ('Q' in t)
                assert abs(h[i, j]) == np.sqrt(lam*U)
                large += 1
            elif set(xy) <= set(DATA):
                assert set(t) <= set(DATA)
            else:
                assert sum(x in HEADS for x in xy) == 1
                if xy == t[::-1] and any(x in DATA for x in xy):
                    walk += abs(h[i, j])
                else:
                    ordinary += abs(h[i, j])
        assert large <= 4
        budget[xy] = (ordinary, walk)
    # Read the three bits beyond each end of a 2- or 3-gap. Those
    # determine both two-letter inputs even in arbitrary illegal strings.
    count = 0
    for inside in ('', '0', '1'):
        peak = 0
        for u, v in product(READ, repeat=2):
            text = u+TAG+inside+TAG+v
            j = 5+len(inside)
            a = READ[u]+READ[text[5:8]]
            b = READ[text[j-3:j]]+READ[v]
            assert a[1] in HEADS and b[0] in HEADS
            # When both exterior payloads are nonheads, each prospective
            # walker sees a missing tag on its short side at distance five.
            both = a[0] not in HEADS and b[1] not in HEADS
            if both:
                assert text[8:10] != TAG and text[j-5:j-3] != TAG
            peak = max(peak, sum(budget[k][0]+budget[k][1]*(.5 if both else 1)
                                 for k in (a, b)))
            count += 1
        assert peak <= 1.5+2*g
        print('gap', len(inside)+2, 'bit', inside or '-', 'peak', peak)
    assert count == 192
    tested = 0
    for l, r in product(('00', '01', '10', '11'), repeat=2):
        for a, b in product(HEADS, DATA):
            def diagonal(x, y):
                text = l+PAYLOAD[x]+TAG+PAYLOAD[y]+r
                if l == r == TAG:
                    return 1.
                d = 1 if x in HEADS else -1
                if (r if d == 1 else l) == TAG:
                    return .5
                gap = side(text[5:] if d == 1 else text[:7], d)[0]
                assert gap in (4, 6)
                return 2.
            assert diagonal(a, b)*diagonal(b, a) >= 1
            tested += 1
    assert tested == 128


def views():
    """Check that both sides see the same gap and all short prices add up."""
    for g in range(2, 6):
        for bits in map(''.join, product('01', repeat=g-2)):
            if TAG in bits:
                continue
            f = TAG+bits+TAG
            for tail in map(''.join, product('01', repeat=5-g)):
                assert side(f+tail, 1) == side(tail+f, -1) == (g, bits)
    for a in ABC:
        text = TAG+PAYLOAD[a]+TAG
        at = [i for i in range(6) if text[i:i+2] == TAG]
        gaps = [(j-i, text[i+2:j]) for i, j in zip(at, at[1:])]
        if a in HEADS:
            assert sorted(g for g, _ in gaps) == [2, 3]
            assert (3, str(int(a in 'XY'))) in gaps
        else:
            assert gaps == [(5, PAYLOAD[a])]


def check():
    views()
    D, w, g, U, lam = 16, 1., .0625, 128, .125
    h = bonds.d8_chiral(w=w, D=D, g=g, lam=lam, U=U, u=1., chi=1.,
                        a=4, V=1, wall_mu=-1)
    q = make_term(h, D, U)
    assert np.array_equal(q, q.conj().T)
    edge_charges(h, g, lam, U)

    def enc(seq):
        return ''.join(PAYLOAD[x]+TAG for x in seq)

    worst = 0
    for seq in product(ABC, repeat=3):
        ket = ''.join(seq)
        goal = {enc(k): v for k, v in act(ket, ABC, 2, h).items()}
        new = act(enc(ket), '01', 8, q)
        for dst in goal.keys() | new.keys():
            worst = max(worst, abs(new.get(dst, 0)-goal.get(dst, 0)))
    assert worst == 0
    print('512 columns, max error', worst)


if __name__ == '__main__':
    check()
