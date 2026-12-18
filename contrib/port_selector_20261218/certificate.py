"""Integer certificates for the two port selectors. No eigensolver or imports from the models."""
from itertools import product
from math import isqrt, prod

# Every entry is an interval of integers divided by S.
S = 6000 * 10**12
ZERO = (0, 0)


def rational(a, b=1):
    assert (a*S) % b == 0
    return (a*S//b,)*2


def radical(a, b):
    # sqrt(a/b)
    t = isqrt(a*S*S//b)
    return t, t+1


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[1], -x[0]


def mul(x, y):
    nums = [a*b for a in x for b in y]
    return min(nums)//S, -(-max(nums)//S)


def phase(j):
    # exp(2 pi i j/3)
    if j % 3 == 0:
        return rational(1), ZERO
    imag = radical(3, 4)
    return rational(-1, 2), imag if j % 3 == 1 else neg(imag)


def scale(x, j=0):
    return tuple(mul(x, t) for t in phase(j))


def check_entries(d, right):
    """Yield (bra, ket, (real, imaginary)) on port, partner and logical."""
    B = 2 if d == 10 else 4
    p = 2 if d == 10 else 3
    side = int(right and d == 13)
    for x, y, c in product(range(p), range(p), range(B)):
        row = x, y, c
        if x != y:
            yield row, row, scale(rational(4, 5) if (x, y) == (0, 2) else rational(1))
        else:
            for z in range(p):
                yield row, (z, z, c), scale(rational(p*(x == z)-1, p), side*(x-z))
    for a in range(1, p):
        coeff = ([1, -1, 0] if a == 1 else [1, 1, -2])[:p]
        mask = 1 << (p-1-a)
        for x, c in product(range(p), range(B)):
            # d=10 uses +|Phi-><01| s^+ - |Phi-><10| s^-.
            # d=13 uses +|N_a><a0| c^dag - |N_a><0a| c.
            row = x, x, c
            col = (a, 0, c ^ mask) if c & mask else (0, a, c ^ mask)
            sign = (1 if c & mask else -1) * (1 if d == 13 else -1)
            magnitude = radical(1, 2 if a == 1 else 6)
            r = mul(rational(3*sign*coeff[x], 5), magnitude)
            yield row, col, scale(r, side*x)
            yield col, row, scale(r, -side*x)


def port_entries(d, half):
    p = 2 if d == 10 else 3
    lam = rational(3 if d == 10 else 4, 40 if half else 20)
    for x, y in product(range(p), repeat=2):
        diagonal = (1-2*(x == y)) if d == 10 else (3*(x == y)-1)
        yield (x, y), (x, y), scale(mul(lam, rational(diagonal)))
        if x != y and min(x, y) == 0:
            yield (x, y), (y, x), scale(mul(lam, rational(2 if d == 10 else 1)))


def build(d, case, half=False):
    """R1 or one end with one extra active port. Unused factors are omitted."""
    p, b = (2, 2) if d == 10 else (3, 4)
    if case == 'R1':
        # At d=10 the two checks use different partners. At d=13 the
        # single P carries a single shared partner.
        dims = (2, 2, 2, 2, 2) if d == 10 else (3, 3, 4, 4)
        right = (0, 3, 4) if d == 10 else (0, 1, 3)
        ops = [((0, 1, 2), check_entries(d, False)), (right, check_entries(d, True))]
    else:
        dims = (p, p, b, p)
        ops = [((0, 1, 2), check_entries(d, case == 'R')), ((0, 3), port_entries(d, half))]
    states = list(product(*map(range, dims)))
    idx = {s: i for i, s in enumerate(states)}
    n = prod(dims)
    A = [[ZERO]*(2*n) for _ in range(2*n)]
    for sites, entries in ops:
        for r, c, (re, im) in entries:
            for j, state in enumerate(states):
                if tuple(state[l] for l in sites) != c:
                    continue
                out = list(state)
                for l, v in zip(sites, r):
                    out[l] = v
                i = idx[tuple(out)]
                for u, v, value in ((i, j, re), (i+n, j+n, re),
                                    (i+n, j, im), (i, j+n, neg(im))):
                    A[u][v] = add(A[u][v], value)
    return A


def positive(A, bound_milli):
    """Prove A/scale > bound_milli/1000 by a lower integer matrix and Bareiss."""
    n = len(A)
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(i))
    M = [[lo for lo, hi in row] for row in A]
    for i, row in enumerate(A):
        # The symmetric interval error has norm in quadratic forms
        # bounded by this diagonal (2|uv| <= u^2+v^2).
        M[i][i] -= sum(hi-lo for lo, hi in row) + bound_milli*(S//1000)
    remaining = set(range(n))
    sizes = []
    while remaining:
        component = [remaining.pop()]
        for i in component:
            others = {j for j in remaining if M[i][j]}
            component.extend(sorted(others))
            remaining -= others
        sizes.append(len(component))
        block = [[M[i][j] for j in component] for i in component]
        old = 1
        for k, row in enumerate(block):
            pivot = row[k]  # leading principal minor
            if pivot <= 0:
                raise ValueError('nonpositive minor', k, pivot)
            for i in range(k+1, len(block)):
                for j in range(k+1, len(block)):
                    num = pivot*block[i][j] - block[i][k]*row[j]
                    block[i][j], rem = divmod(num, old)
                    assert rem == 0
            old = pivot
    return len(sizes), max(sizes)


BOUNDS = {10: (228, -86, -86, -30, -30), 13: (461, -201, -174, -61, -52)}
CASES = [('R1', False), ('L', False), ('R', False), ('L', True), ('R', True)]


if __name__ == '__main__':
    for d, bounds in BOUNDS.items():
        for (case, half), m in zip(CASES, bounds):
            matrix = build(d, case, half)
            blocks, biggest = positive(matrix, m)
            print(f'd={d} {case:2} half={int(half)} dim={len(matrix)//2:3} '
                  f'> {m}/1000   real blocks={blocks} max={biggest}')
