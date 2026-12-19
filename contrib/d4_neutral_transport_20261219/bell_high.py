"""Integer maximal minors for simultaneous Bell tests. Standard library only."""
from fractions import Fraction
from itertools import combinations_with_replacement as monomials, product


def inverse(a, scale):
    n = len(a)
    b = [[Fraction(x) for x in row]+[Fraction(scale*int(j == i)) for j in range(n)]
         for i, row in enumerate(a)]
    for i in range(n):
        c = b[i][i]
        assert c  # positive definite
        b[i] = [x/c for x in b[i]]
        for j in range(n):
            if j != i and b[j][i]:
                b[j] = [x-b[j][i]*y for x, y in zip(b[j], b[i])]
    assert all(x.denominator == 1 for row in b for x in row[n:])
    return [[int(x) for x in row[n:]] for row in b]


def singleton(z):
    # H=2(P_01 + z(1-P_12) + P_23) for normalized singlets.
    def singlet(a, b):
        return b-a
    def entry(a, b):
        ans = int(a == b)*2*z
        for i, m in enumerate([1, -z, 1]):
            if a[:i]+a[i+2:] == b[:i]+b[i+2:]:
                ans += m*singlet(*a[i:i+2])*singlet(*b[i:i+2])
        return ans
    words = list(product(range(2), repeat=4))
    return [[entry(a, b) for b in words] for a in words]


def kernel():
    # Exact interpolation of N=8z(z+1)H^{-1} with a fourth point check.
    def get(z):
        return inverse(singleton(z), 8*z*(z+1))
    a, b, c, d = [get(z) for z in range(1, 5)]
    for r in range(16):
        for s in range(16):
            assert d[r][s] == a[r][s]-3*b[r][s]+3*c[r][s]
    def leak(M, i, j, t, l, h, g, w):
        # b_t is the unnormalized triplet with index sum t.
        bit = t-h
        if bit < 0 or bit > 1:
            return 0
        return M[8*i+2*g+bit][8*j+2*w+l]
    tensor = {}
    for i, j in ((0, 1), (1, 0), (0, 0)):
        for t, l, h, g, w in product(range(3), range(2), range(2), range(4), range(4)):
            def weight(M):
                v = leak(M, i, j, t, l, h, g, w)
                if i == j:
                    v -= leak(M, 1, 1, t, l, h, g, w)
                return v
            x, y, z = map(weight, (a, b, c))
            assert z == 2*y-x
            if x or y:
                tensor[(i, j, t, l, h, g, w)] = (2*x-y, y-x)
    # At large z the four direct-space tests on the spectator mean are
    # in the row span of the leading leakage tensor.
    leading = [[tensor.get((i, j, t, l, h, g, w), (0, 0))[1]
                for h, g, w in product(range(2), range(4), range(4))]
               for (i, j), t, l in product(((0, 1), (1, 0), (0, 0)), range(3), range(2))]
    assert rank(leading, exact=True) == 8
    for t, l, r, k in ((0, 1, -1, 0), (2, 0, -1, 0), (0, 0, 1, 1), (2, 1, 1, 0)):
        row = []
        for h, g, w in product(range(2), range(4), range(4)):
            def test(M):
                return sum(leak(M, i, i, t, l, h, g, w)-leak(M, i, i, r, k, h, g, w)
                           for i in (0, 1))
            x, y, z = map(test, (a, b, c))
            assert z == 2*y-x
            row.append(y-x)
        leading.append(row)
    assert rank(leading, exact=True) == 8
    return tensor


def rank(rows, exact=False):
    pivots, p = {}, 1000003
    for row in rows:
        v = list(map(Fraction, row)) if exact else list(row)
        for i in sorted(pivots):
            if v[i]:
                v = [x-v[i]*y for x, y in zip(v, pivots[i])]
                if not exact:
                    v = [x % p for x in v]
        j = next((i for i, x in enumerate(v) if x), None)
        if j is not None:
            if exact:
                pivots[j] = [x/v[j] for x in v]
            else:
                t = pow(v[j], -1, p)
                pivots[j] = [t*x % p for x in v]
    return len(pivots)


def macaulay():
    # Multiply by every quadratic monomial in the four input coordinates.
    tensor = kernel()
    tri = list(monomials(range(4), 3))
    rows = []
    for uv in monomials(range(4), 2):
        for (i, j), t, l in product(((0, 1), (1, 0), (0, 0)), range(3), range(2)):
            row = {}
            for h, g, w in product(range(2), range(4), range(4)):
                coeff = tensor.get((i, j, t, l, h, g, w))
                if coeff:
                    col = 8*tri.index(tuple(sorted(uv+(w,))))+4*h+g
                    assert col not in row
                    row[col] = coeff
            rows.append(row)
    return rows


def components(rows):
    todo = set(range(160))
    while todo:
        cols = {min(todo)}
        while True:
            block = [r for r in reversed(rows) if cols.intersection(r)]
            new = cols.union(*block)
            if new == cols:
                break
            cols = new
        todo -= cols
        yield [[r.get(j, (0, 0)) for j in sorted(cols)] for r in block]


def evaluate(block, z):
    return [[a+b*z for a, b in row] for row in block]


def choose(block):
    # Select rows independent modulo a prime at z=1.
    prime = 1000003
    pivots, selected = {}, []
    for row, v in zip(block, evaluate(block, 1)):
        for i in sorted(pivots):
            v = [(x-v[i]*y) % prime for x, y in zip(v, pivots[i])]
        j = next((i for i, x in enumerate(v) if x), None)
        if j is not None:
            a = pow(v[j], -1, prime)
            pivots[j] = [a*x % prime for x in v]
            selected.append(row)
    assert len(selected) == len(block[0])
    return selected


def determinant(A):
    n = len(A)
    sign = denom = 1
    for i in range(n-1):
        if not A[i][i]:
            k = next((j for j in range(i+1, n) if A[j][i]), None)
            if k is None:
                return 0
            A[k], A[i] = A[i], A[k]
            sign *= -1
        for j in range(i+1, n):
            for k in range(i+1, n):
                a, r = divmod(A[i][i]*A[j][k]-A[j][i]*A[i][k], denom)
                assert not r
                A[j][k] = a
        denom = A[i][i]
    return sign*A[-1][-1]


def coefficients(block):
    # Degree <= number of rows. Newton forward differences at consecutive integers.
    n = len(block)
    a = [determinant(evaluate(block, z)) for z in range(n+1)]
    basis = [Fraction(1)]
    coeff = [Fraction(0)]*(n+1)
    for j in range(n+1):
        for k, v in enumerate(basis):
            coeff[k] += a[0]*v
        a = [v-u for u, v in zip(a, a[1:])]
        basis = [(x-j*y)/(j+1) for x, y in zip([Fraction(0)]+basis, basis+[Fraction(0)])]
    assert all(t.denominator == 1 for t in coeff)
    assert coeff[0] and all(t*coeff[0] >= 0 for t in coeff)
    return list(map(int, coeff))


if __name__ == '__main__':
    rows = macaulay()
    full, joint = 0, 0
    for block in components(rows):
        A = evaluate(block, 0)
        B = [[b for _, b in row] for row in block]
        joint += rank([b+a for b, a in zip(B, A)]+[[0]*len(b)+b for b in B])
        sq = choose(block)
        c = coefficients(sq)
        degree = max(i for i, x in enumerate(c) if x)
        full += len(sq)
        print(len(block), 'by', len(sq), 'minor degree', degree, 'constant sign', '+' if c[0] > 0 else '-')
    assert (len(rows), full, joint) == (180, 160, 240)
    print('leading tensor rank before/after mean tests: 8, 8')
    print('two-block rank modulo 1000003:', joint)
    print('full rank for every real ratio z >= 0 after clearing the common denominator')
