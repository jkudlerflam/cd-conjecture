"""Reconstruct the projected seven-state symbol from the carrier and W words.

The carrier solve uses transfer across successive rows of the square grid.
It does not import the search code or the previous finite-size resolvents.
The real/imaginary components of Hermitian matrix elements are explicit.
"""
from fractions import Fraction as F


def matvec(matrix, vector):
    return [sum(x*y for x, y in zip(row, vector)) for row in matrix]


def inverse(matrix):
    size = len(matrix)
    augmented = [list(row) + [F(i == j) for j in range(size)]
                 for i, row in enumerate(matrix)]
    for i in range(size):
        pivot = next(j for j in range(i, size) if augmented[j][i])
        augmented[i], augmented[pivot] = augmented[pivot], augmented[i]
        scale = augmented[i][i]
        augmented[i] = [v/scale for v in augmented[i]]
        for j in range(size):
            if i != j and augmented[j][i]:
                scale = augmented[j][i]
                augmented[j] = [v-scale*w for v, w in zip(augmented[j], augmented[i])]
    return [row[size:] for row in augmented]


def carrier_hopping(n, mass):
    """Exact T from the common real two-clock carrier at the antisymmetric port."""
    s = n+1
    zero = [F(0)]*s
    identity = [[F(i == j) for j in range(s)] for i in range(s)]

    def transverse(v):
        return [2*mass*x - (v[j-1] if j else 0) - (v[j+1] if j+1 < s else 0)
                for j, x in enumerate(v)]

    def propagate(first, rhs):
        # Dirichlet x[-1]=0, x[0]=first. Return x[0],...,x[s].
        rows = [zero, first]
        for b in rhs:
            rows.append([d-a-c for d, a, c in zip(transverse(rows[-1]), rows[-2], b)])
        return rows[1:]

    empty = [zero for _ in range(s)]
    transfer = list(zip(*(propagate(e, empty)[-1] for e in identity)))
    inverse_transfer = inverse(transfer)

    def solve(rhs):
        tail = propagate(zero, rhs)[-1]
        first = matvec(inverse_transfer, [-v for v in tail])
        rows = propagate(first, rhs)
        assert rows[-1] == zero
        padded = [zero] + rows
        for i in range(s):
            assert [d-a-c for d, a, c in zip(transverse(rows[i]), padded[i], padded[i+2])] == rhs[i]
        return rows[:-1]

    source = [[F((i, j) == (n, 0)) for j in range(s)] for i in range(s)]
    x = solve(source)
    right_sources = [[[x[i][j] if j == b else F(0) for j in range(s)] for i in range(s)]
                     for b in range(n)]
    solutions = [solve(b) for b in right_sources]
    return [[-2*sum(x[i][c]*y[i][c] for c in range(s)) for y in solutions] for i in range(n)]


def rational_n4_clock():
    # Squared, normalized ground-state amplitudes of the five-vertex path.
    return [F(x, 12) for x in (1, 3, 4, 3, 1)]


def clock_controls(weights):
    """Diagonal-project the L1 field and both exchanges on literal W words."""
    n = len(weights)-1
    left, ll, rr = [0]*n, [0]*(n-1), [0]*(n-1)
    for head, probability in enumerate(weights):
        # The head can be at any one of n+1 physical sites. For swap i<-i+1,
        # place the single excitation on bit i+1, then inspect adjacent symbols.
        for i in range(n):
            word = ['L1' if j == i else 'L0' for j in range(head)] + ['W'] + [
                'R1' if j == i else 'R0' for j in range(head, n)]
            if 'L1' in word:
                left[i] += probability
            if i:
                for a, b in zip(word[:-1], word[1:]):
                    if (a, b) == ('L0', 'L1'):
                        ll[i-1] += probability
                    if (a, b) == ('R0', 'R1'):
                        rr[i-1] += probability
    return left, ll, rr


def onsite_matrix(weights, mu, eta, kl, kr):
    left, ll, rr = clock_controls(weights)
    n = len(left)
    matrix = [[(F(0), F(0)) for _ in range(n)] for _ in range(n)]
    for i, w in enumerate(left):
        matrix[i][i] = (mu+eta*w, F(0))
    for i, (a, b) in enumerate(zip(ll, rr)):
        re, im = [a*x+b*y for x, y in zip(kl, kr)]
        matrix[i][i+1], matrix[i+1][i] = (re, im), (re, -im)
    return matrix


def cadd(z, w):
    return z[0]+w[0], z[1]+w[1]


def cmul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def gaussian_det(matrix):
    """Division-free determinant by signed subset expansion."""
    size = len(matrix)
    minors = {0: (F(1), F(0))}
    for row in matrix:
        next_row = {}
        for mask, value in minors.items():
            for col in range(size):
                bit = 1 << col
                if not mask & bit:
                    sign = -1 if (mask >> (col+1)).bit_count() % 2 else 1
                    z = cmul(value, row[col])
                    next_row[mask | bit] = cadd(next_row.get(mask | bit, (0, 0)), (sign*z[0], sign*z[1]))
        minors = next_row
    return minors[(1 << size)-1]


def matrix_at(t, m, q, chart='tan'):
    n = len(t)
    cosine = 1-q*q if chart == 'tan' else q*q-1
    return [[((1+q*q)*m[i][j][0] + cosine*(t[i][j]+t[j][i]),
              (1+q*q)*m[i][j][1] + 2*q*(t[i][j]-t[j][i]))
             for j in range(n)] for i in range(n)]


def determinant_and_cofactor(d):
    p, im = gaussian_det(d)
    assert im == 0
    c = F(0)
    for j in range(len(d)):
        principal = [row[:j]+row[j+1:] for i, row in enumerate(d) if i != j]
        minor, im = gaussian_det(principal)
        assert im == 0
        c += minor
    return p, c


def inertia_at_crossing(t, m, chart, a, b, onsite_error=F(0)):
    """Certify the number of negative and positive bands beside a simple root.

    Sign-stable leading minors of the first n-1 orbitals give the inertia
    of that nonsingular principal block by Hermitian LDL*. The vanishing
    determinant of the full matrix then makes its last Schur pivot zero.
    """
    n = len(t)
    q = (a+b)/2
    centre = matrix_at(t, m, q, chart)
    mnorm = max(sum(abs(re)+abs(im) for re, im in row) for row in m)
    symmetric = max(sum(abs(t[i][j]+t[j][i]) for j in range(n)) for i in range(n))
    skew = max(sum(abs(t[i][j]-t[j][i]) for j in range(n)) for i in range(n))
    radius = (b-a)/2
    bound_q = max(abs(a), abs(b))
    error = 2*radius*(bound_q*(mnorm+symmetric)+skew)+(1+bound_q**2)*onsite_error
    signs = [1]
    for size in range(1, n):
        principal = [row[:size] for row in centre[:size]]
        det, im = gaussian_det(principal)
        assert im == 0
        norm = max(sum(abs(re)+abs(im) for re, im in row) for row in principal)
        tolerance = (norm+error)**size - norm**size
        if abs(det) <= tolerance:
            # Determinant/slope certification does not require this auxiliary
            # sequence of principal minors to be usable.
            return None
        signs.append(1 if det > 0 else -1)
    negative = sum(x != y for x, y in zip(signs, signs[1:]))
    return dict(negative=negative, positive=n-1-negative, zero=1)
