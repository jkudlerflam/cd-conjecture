"""Check the defect code, closure counts and entropy budgets on small cycles."""
from collections import Counter
from math import comb


def encode(mask, L, b):
    walls = [i for i in range(L) if (mask >> i) & 1]
    if len(walls) < 3:
        return (1 << L) - 1, mask
    ell = [j-i for i, j in zip(walls, walls[1:]+[walls[0]+L])]
    bad = [x != b for x in ell]
    if not any(bad):
        return None
    r = sum(bad)
    w = sum(max(x-b, int(x < b)) for x in ell)
    long = sum(max(0, x-b) for x in ell)
    length = sum(x for x in ell if x != b)
    assert length % b == 0 and r <= w <= length <= (b+1)*w
    f = length // b
    cuts = sum(a or c for a, c in zip(bad, bad[1:]+bad[:1]))
    good_runs = cuts-r
    cuts_target = good_runs + f
    assert cuts <= 2*r and good_runs <= r
    assert cuts+cuts_target <= 5*w and r+f <= 3*w
    assert 2*(cuts+cuts_target) + r+f <= 13*w
    assert b*(cuts+cuts_target) + long + 2*length <= (7*b+3)*w
    marked = 0
    for i, x in zip(walls, ell):
        if x != b:
            for j in range(i, i+x):
                marked |= 1 << (j % L)
    assert marked.bit_count() == length
    return marked, marked & mask


def decode(key, L, b):
    marked, mask = key
    for i in range(L):
        if not (marked >> ((i-1) % L)) & 1:
            continue
        j = i
        while not (marked >> j) & 1:
            mask |= 1 << j
            assert not any((marked >> ((j+k) % L)) & 1 for k in range(b))
            j = (j+b) % L
    return mask


def check(L, b):
    numbers = Counter()
    for mask in range(1 << L):
        key = encode(mask, L, b)
        if key is None:
            numbers[0] += 1
        else:
            assert decode(key, L, b) == mask
            numbers[key[0].bit_count()] += 1
    assert numbers[0] == b
    for d, count in numbers.items():
        if d:
            assert count <= comb(L, d)*2**d
    print('b', b, 'L', L, 'sectors by marked length', dict(sorted(numbers.items())))


if __name__ == '__main__':
    for b, J in [(4, 3), (4, 4), (5, 3), (6, 3)]:
        check(b*J, b)
