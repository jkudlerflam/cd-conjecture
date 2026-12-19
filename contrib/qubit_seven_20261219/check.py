"""Exact support and rank certificates. Optional independent floating reconstruction."""
from itertools import product
from seven import DATA, WORDS, PAIRS, LEFT, RIGHT, MID, FIXED, OUT, factors, rows, COSTS, RAISED


def phase():
    sets = [{(x+y)[j:j+6] for x, y in product(WORDS, repeat=2)} for j in range(5)]
    assert sum(map(len, sets)) == len(factors(6)) == len(set.union(*sets))
    for r in (6, 7):
        assert all('1111' not in w for w in factors(r))
    assert len(set(LEFT)) == len(set(RIGHT)) == 15 and set(LEFT).isdisjoint(RIGHT)
    assert set(LEFT) == {u[:-1] for u in PAIRS}
    assert set(RIGHT) == {u[1:] for u in PAIRS}
    assert set(LEFT) | set(RIGHT) <= factors(7)
    print('phase sizes', list(map(len, sets)), 'good windows', len(factors(7)))


def high():
    good = factors(7)
    assert good.isdisjoint(RAISED)
    assert len(MID) == len(COSTS)
    assert all(s[2:4] == '11' and '1111' in s for s in MID)
    assert all('1111' in w for w in OUT)
    assert len(set(OUT)) == 15
    outputs = set()
    for u in PAIRS:
        for d, a, t in FIXED:
            if LEFT[d] == u[:-1]:
                outputs.add(str(a)+MID[t]+u[-1])
        for w in OUT:
            outputs.add(u[0]+w)
    assert all(s[1:-1] != MID[-1] or s[-1] == '0' for s in outputs)
    # The separator already accounts for the next two bits on the right.
    for w in outputs:
        for l, r in product(WORDS, repeat=2):
            z = l+w+'01'+r
            assert sum(z[j:j+5] == '01111' for j in range(len(z)-4)) == 1
            q = sum(RAISED.get(z[i:i+7], int(z[i:i+7] not in good))
                    for i in range(len(z)-6))
            assert q == COSTS[MID.index(w[1:-1])]
    print('emitted patterns', len(outputs), 'distinct surroundings checked', len(outputs)*25)


def ranks():
    # Symmetric diagonal rows are divided by two before reduction mod 2.
    # The off-diagonal antisymmetric rows then coincide with a subset.
    R = []
    for indices in rows():
        assert len(indices) == len(set(indices))
        R.append(sum(1 << i for i in indices))
    assert len(R) == 625 and max(R).bit_length() <= 675
    pivots = {}
    for diag in (False, True):
        for i in range(25):
            for j in ([i] if diag else range(i)):
                v = R[25*i+j]
                if i != j:
                    v ^= R[25*j+i]
                while v and v.bit_length() in pivots:
                    v ^= pivots[v.bit_length()]
                assert v
                pivots[v.bit_length()] = v
        print('rank mod 2', 'including diagonal' if diag else 'off diagonal', len(pivots))
    assert len(pivots) == 325


def independent(weighted=False):
    import numpy as np
    from seven import compile_bond
    rng = np.random.default_rng(20261219)
    X = rng.normal(size=(25, 25)) + 1j*rng.normal(size=(25, 25))
    H = X+X.conj().T
    Q, G, F = compile_bond(H, weighted=weighted)
    for M in (Q, G, F):
        assert np.allclose(M, M.conj().T)
    ids = [int(s, 2) for s in PAIRS]

    def embed(M):
        return np.kron(M, np.eye(2)) + np.kron(np.eye(2), M)

    Y = embed(G)[:, ids]
    assert np.max(abs(Y[ids])) < 1e-12
    assert all(format(i, '08b')[3:5] == '11' for i in np.flatnonzero(np.linalg.norm(Y, axis=1)))
    if weighted:
        for i in np.flatnonzero(np.linalg.norm(Y, axis=1)):
            m = MID.index(format(i, '08b')[1:-1])
            Y[i] /= np.sqrt(COSTS[m])
    projected = embed(F)[np.ix_(ids, ids)] - Y.conj().T @ Y
    err = np.max(np.abs(projected-H))
    print('weighted' if weighted else 'run count', 'literal eight-bit maximum error below 1e-10', bool(err < 1e-10))
    assert err < 1e-10


if __name__ == '__main__':
    import sys
    phase()
    high()
    ranks()
    if '--literal' in sys.argv:
        independent()
        independent(True)
