"""Check the two hierarchical determinant coefficients as integer polynomials."""

from collections import defaultdict
from itertools import combinations, permutations, product
from math import comb, prod

from rational_slope import factorial_minor_ratios


def sign(order):
    inversions = sum(a > b for a, b in combinations(order, 2))
    return (-1) ** inversions


def minor(matrix, rows, cols):
    return sum(sign(order) * prod(matrix[i][j] for i, j in zip(rows, order))
               for order in permutations(cols))


def full_coefficients(matrix):
    """Leibniz expansion of det(I+bJ+yE(K+sH)E), with an asymmetric real H."""
    n = len(matrix)
    entries = {}
    for i in range(n):
        for j in range(n):
            # Each tuple contains the powers of y, s, b and an integer weight.
            terms = [(1, i+j, 0, matrix[i][j]), (1, i+j+1, 0, 1+2*i-3*j)]
            if i == j:
                terms.append((0, 0, 0, 1))
            elif abs(i-j) == 1:
                terms.append((0, 0, 1, j-i))
            entries[i, j] = terms

    coeff = defaultdict(int)
    for order in permutations(range(n)):
        orientation = sign(order)
        for factors in product(*(entries[i, j] for i, j in enumerate(order))):
            y, s, b, weights = zip(*factors)
            coeff[sum(y), sum(s), sum(b)] += orientation * prod(weights)
    return coeff


def tail_coefficient(length, power):
    """Coefficient of b**power in the continuant of I+bJ on a path."""
    if power < 0 or power > length or power % 2:
        return 0
    pairs = power // 2
    return comb(length-pairs, pairs)


def check(n):
    matrix = [[comb(2*i+2*j+4, 2*j+1) for j in range(n)] for i in range(n)]
    pivots, adjacent = factorial_minor_ratios(n)
    coeff = full_coefficients(matrix)
    assert all(value == 0 for (r, q, _), value in coeff.items() if q < r*(r-1))
    for r in range(n+1):
        q = r*(r-1)
        rows = tuple(range(r))
        pivot_minor = minor(matrix, rows, rows)
        assert pivot_minor > 0
        if r:
            assert pivots[r-1] * minor(matrix, rows[:-1], rows[:-1]) == pivot_minor
        for b in range(n+1):
            assert coeff[r, q, b] == pivot_minor * tail_coefficient(n-r, b)
        imbalance = 0
        if 0 < r < n:
            shifted = (*rows[:-1], r)
            imbalance = minor(matrix, rows, shifted) - minor(matrix, shifted, rows)
            assert imbalance > 0
            assert adjacent[r] * pivot_minor == imbalance
        for b in range(1, n+1, 2):
            assert coeff[r, q+1, b] == imbalance * tail_coefficient(n-r-1, b-1)
    print(f"n={n} all {n+1} leading coefficients and first odd corrections agree")


if __name__ == "__main__":
    for size in range(1, 7):
        check(size)
