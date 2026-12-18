"""Check every legal factor, local rewrite and local gate count using integers."""
from itertools import product
from collections import defaultdict


def phases(W, r):
    m = (4+r+4)//5
    sets = [set() for _ in range(5)]
    for s in product(W, repeat=m):
        full = ''.join(s)
        for i in range(5):
            sets[i].add(full[i:i+r])
    assert sum(map(len, sets)) == len(set.union(*sets))
    return {word: i for i, block in enumerate(sets) for word in block}


def check(W):
    data = {s[:3] for s in W}
    p6 = phases(W, 6)
    p7 = phases(W, 7)
    p8 = phases(W, 8)
    gates = {s+'01'+t for s, t in product(data, repeat=2)}
    assert gates == {v for v in p8 if p8[v] == 0}
    assert all(p6[v[:-1]] == i and p6[v[1:]] == (i+1)%5 for v, i in p7.items())
    assert all(p7[v[1:]] == (p7[v[:-1]]+1)%5 for v in map(''.join, product('01', repeat=8))
               if v[1:] in p7 and v[:-1] in p7)
    # Generate all length 20 strings avoiding a bad length-seven factor.
    good = set(p7)
    for m in range(8, 21):
        good = {v+c for v in good for c in '01' if v[-6:]+c in p7}
    fired = [v for v in good if v[6:14] in gates]
    context = defaultdict(set)
    for v in fired:
        assert p7[v[6:13]] == 0
        context[(v[:6], v[14:])].add(v[6:14])
    assert fired and all(s == gates for s in context.values())
    # All strings of length 21, dynamic program on their last seven digits.
    current = {'': 0}
    for length in range(1, 22):
        nxt = {}
        for s, count in current.items():
            for bit in '01':
                a = s+bit
                suffix = a[-7:]
                if length == 14 and suffix in p7:
                    continue  # fixed central bad window at sites 7,...,13
                nxt[suffix] = max(nxt.get(suffix, 0), count+int(a in gates))
        current = nxt
    bound = max(current.values())
    assert bound <= 4
    print(len(W), 'phase counts', len(p6), len(p7), len(p8),
          'legal 20', len(good), 'active', len(fired),
          'contexts', len(context), 'max gates touching bad', bound)


if __name__ == '__main__':
    W = tuple(s+'01' for s in ('000','001','100','101','110','111'))
    check(W)
    for omit in W:
        check(tuple(x for x in W if x != omit))
