"""Exact matrix-unit histories with two data bits or one of three excited labels."""
from collections import Counter
from itertools import product

# state index 0..3 carries those two bits, 4..6 an excited label (one state per label)
BITS = [0, 1, 2, 3, 0, 0, 0]
Q = [0, 2, 2, 0, 1, 2, 3]


def sign(seq):
    seen = inv = 0
    for i in seq:
        assert seen & (1 << i) == 0
        inv ^= (seen >> i).bit_count() & 1
        seen |= 1 << i
    return 1-2*inv


def check(rows):
    J = 3
    assert all(sorted(sum(row, ())) == list(range(J)) for row in rows)
    N = len(rows)
    edges = range(N*J)
    tiles = [(r, t) for r, row in enumerate(rows) for t in row]
    link = lambda r, x: (r % N)*J+x
    ports = [([link(r-1, x) for x in t], [link(r, x) for x in t]) for r, t in tiles]
    counts = Counter()
    twists = set()
    for state in product(range(7), repeat=N*J):
        def change(pair, labels):
            a, b = pair
            return sum(labels[state[j]] for j in b)-sum(labels[state[j]] for j in a)
        if any(change(z, Q) % 4 for z in ports):
            continue
        data = tuple(BITS[i] for i in state)
        diff = [change(z, [v.bit_count() for v in BITS]) for z in ports]
        excited = [e for e in edges if state[e] >= 4]
        groups = [{j} for j in range(len(tiles))]
        for e in excited:
            joined = [g for g in groups if any(e in ports[j][0]+ports[j][1] for j in g)]
            groups = [g for g in groups if g not in joined]+[set.union(*joined)]
        for group in groups:
            assert sum(diff[j] for j in group) % 2 == 0
        counts['histories'] += 1
        counts['odd'] += any(d % 2 for d in diff)
        counts['pairing'] += any(abs(d) >= 2 for d in diff)
        counts['charged'] += any(Q[state[i]] % 2 for i in excited)
        valid = 0
        for choices in product((0, 1), repeat=len(excited)):
            rho = dict(zip(excited, choices))
            if any((sum(rho.get(e, 0) for e in a+b)+d) % 2
                   for (a, b), d in zip(ports, diff)):
                continue
            valid += 1
            wd = []
            coef = 1
            sx = st = 0
            for group in groups:
                word = []
                for j in sorted(group):
                    r, sites = tiles[j]
                    for out in (1, 0):
                        leg = []
                        for x, e in zip(sites, ports[j][out]):
                            bits = data[e] | (rho.get(e, 0) << 2)
                            for u in range(3):
                                if bits & (1 << u):
                                    leg.append(6*e+2*u+out)
                                    sx ^= int(x < sites[0])
                                    st ^= int(r == 0 and not out)
                        word.extend(leg if out else reversed(leg))
                kept = [i for i in word if (i//2) % 3 < 2]
                assert len(kept) % 2 == 0
                coef *= sign(word)*sign(kept)
                wd.extend(kept)
            coef *= sign(wd)
            twists.add((sx, st))
            for p in (-1, 1):
                # spatial sign = -p, temporal signs -1 and +1
                got = coef*(-p)**sx*((-1)**st+p)
                assert got == (2 if p == (-1)**st else 0)
        assert valid == 2**(len(excited)-len(tiles)+len(groups))
        counts['decorations'] += valid
    # The first tiling has a second cut (1|2) which no interval crosses.
    spatial = (0, 1) if len(rows[0]) == 1 else (0,)
    assert twists == set(product(spatial, (0, 1))) and min(counts.values()) > 0
    print('tile sizes', [[len(t) for t in row] for row in rows], dict(counts))


if __name__ == '__main__':
    check([[(2, 0), (1,)], [(0, 1), (2,)]])
    check([[(2, 0, 1)], [(1, 2), (0,)]])
