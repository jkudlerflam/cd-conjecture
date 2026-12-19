"""Range-eight gapped qubit term for the seven-state mobile trimer."""
from itertools import product
import numpy as np

from wall import HEADS, TAG, act, bonds, edge_charges, price, side

ABC = '01ABXYW'
PAYLOAD = dict(zip(ABC, ('000', '100', '010', '001', '011', '101', '110')))
PENALTY = set("""
01010100 01001001 10100101 10110101 01001101 00101011 10101011
01001110 00101110
""".split())


def expensive(a, b):
    return a in HEADS and (b in HEADS or (a in 'AB' and b == 'W'))


def check_penalty():
    hits = {k: [] for k in PENALTY}
    for a, b in product(ABC, repeat=2):
        text = TAG+PAYLOAD[a]+TAG+PAYLOAD[b]+TAG
        places = [i for i in range(5) if text[i:i+8] in PENALTY]
        assert len(places) == int(expensive(a, b))
        for i in places:
            hits[text[i:i+8]].append(a+b)
        if a in 'AB' and b == 'W':
            assert places == [2]
    assert all(hits.values())
    return hits


def make_term(h, D, U):
    """Use the parent's diagonal with a=4 and unit express termination."""
    pairs = [x+y for x, y in product(ABC, repeat=2)]
    # The price helper calls the neutral payload 110 P and the missing
    # 111 Q. For this compiler their prices are the W price and U.
    diag = {'0': h[0, 0].real, '1': h[8, 8].real, 'P': h[-1, -1].real, 'Q': U}
    letter = {'0': diag['0'], '1': diag['1'], 'A': 4, 'B': 4,
              'X': 4+D, 'Y': 4+D, 'W': diag['P']}
    termination = np.array([int(x == 'W' and y in 'XY') for x, y in pairs])
    expected = [(letter[x]+letter[y])/2+U*expensive(x, y) for x, y in pairs]
    assert np.allclose(np.diag(h), np.array(expected)+termination, rtol=0, atol=1e-12)
    gate = h - np.diag(np.diag(h)) + np.diag(termination)
    v = np.zeros(256)
    for i in range(256):
        text = f'{i:08b}'
        v[i] = sum(price(side(text[:7], d), D, U, diag) for d in (-1, 1))
        v[i] += int(TAG not in text[:6]) + U*int(text in PENALTY)
    q = np.diag(v).astype(complex)
    index = [int(PAYLOAD[x]+TAG+PAYLOAD[y], 2) for x, y in pairs]
    q[np.ix_(index, index)] += gate
    return q


def check():
    for pattern, pairs in sorted(check_penalty().items()):
        print(pattern, *pairs)
    D, w, g, U, lam, hb = 16, .5, .0625, 128, .125, 4
    h = bonds.d7_chiral(w=w, D=D, g=g, lam=lam, U=U, hb=hb, e=1., chi=1.,
                        a=4, nu=-1, weak=1/1024)
    q = make_term(h, D, U)
    assert np.array_equal(q, q.conj().T)
    # Check that ordinary walks, switches and conversion have the same
    # edge charges as for eight states. Padding by a dummy Q only in this
    # audit lets the neighbourhood checker see the unused payload too.
    common = np.zeros((64, 64), complex)
    pairs = [x+y for x, y in product(ABC, repeat=2)]
    for i, j in zip(*h.nonzero()):
        if i == j:
            continue
        x, y = pairs[i], pairs[j]
        if 'WW' in (x, y):
            assert {x, y} in ({'WW', 'XB'}, {'WW', 'YA'}) and abs(h[i, j]) == lam
        elif 'W' in x and x == y[::-1]:
            assert (x in ('AW', 'BW') or y in ('AW', 'BW')) and abs(h[i, j]) == hb
        else:
            common[8*(i//7)+i%7, 8*(j//7)+j%7] = h[i, j]
    edge_charges(common, g, lam, U)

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
    print('343 columns, maximum error', worst)


if __name__ == '__main__':
    check()
