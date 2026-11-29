"""Exact vacuum/one-payload reduction directly from the seven-state rules.

All amplitudes are rational for rational scalar carrier mass. No author
hopping formula, seed data, fermion signs, or logical hopping are inputs.
"""
from fractions import Fraction as Q
from itertools import product


def grid_green(n, mass):
    """Invert the two open walks by exact LDL^T factorization."""
    positions = list(product(range(n + 1), repeat=2))
    size = len(positions)
    matrix = [[2 * mass if a == b else -Q(sum(abs(x-y) for x, y in zip(a, b)) == 1)
               for b in positions] for a in positions]
    lower = [[Q(int(i == j)) for j in range(size)] for i in range(size)]
    pivots = []
    for i in range(size):
        for j in range(i):
            inner = sum(lower[i][k] * pivots[k] * lower[j][k] for k in range(j))
            lower[i][j] = (matrix[i][j] - inner) / pivots[j]
        pivots.append(matrix[i][i] - sum(lower[i][k]**2 * pivots[k] for k in range(i)))
        assert pivots[-1] > 0, "charged pair must be gapped"
    columns = []
    for j in range(size):
        forward = []
        for i in range(size):
            forward.append(int(i == j) - sum(lower[i][k]*forward[k] for k in range(i)))
        column = [forward[i]/pivots[i] for i in range(size)]
        for i in reversed(range(size)):
            column[i] -= sum(lower[k][i]*column[k] for k in range(i+1, size))
        columns.append(column)
    assert all(columns[i][j] == columns[j][i] for i in range(size) for j in range(size))
    return positions, columns


def signed_walk_gauge(n, heads, bits, pos):
    parity = 0
    for cell, (head, j) in enumerate(zip(heads, pos)):
        if head == 'A':
            crossed = (bits >> (cell * n)) & ((1 << j) - 1)
            parity += crossed.bit_count()
    return (-1) ** (parity % 2)


def literal_reduction(n, mass):
    """Contract -(C R B)^T R (C R B) in the actual port/conversion words.

    B maps WW to BA-AB at the contacting endpoints; C acts on AR1/BR0.
    For fixed physical headings and bits the signed propagator is a
    diagonal sign conjugation of the scalar grid Green function. Its
    projection amplitudes alpha^2 at each port have been divided out.
    """
    positions, green = grid_green(n, mass)
    endpoint = (n, 0)
    source = positions.index(endpoint)
    size = len(positions)
    bit_inputs = [0] + [1 << i for i in range(2*n)]
    columns = []
    for bits in bit_inputs:
        groups = {}
        for heads, port in [(('B', 'A'), 1), (('A', 'B'), -1)]:
            source_sign = port * signed_walk_gauge(n, heads, bits, endpoint)
            for j, pos in enumerate(positions):
                weight = green[j][source] * source_sign * signed_walk_gauge(n, heads, bits, pos)
                for cell, (head, vertex) in enumerate(zip(heads, pos)):
                    if vertex == n:
                        continue
                    mask = 1 << (n*cell + vertex)
                    if (head == 'A') != bool(bits & mask):
                        continue
                    target_heads = list(heads)
                    target_heads[cell] = 'B' if head == 'A' else 'A'
                    key = tuple(target_heads), bits ^ mask
                    vec = groups.setdefault(key, [Q(0)] * size)
                    vec[j] += weight * signed_walk_gauge(n, *key, pos)
        columns.append(groups)
    propagated = [
        {key: [sum(r*x for r, x in zip(row, vector)) for row in green]
         for key, vector in groups.items()} for groups in columns
    ]
    gram = [[-sum(sum(x*y for x, y in zip(left[key], right[key]))
                  for key in left.keys() & right.keys()) for right in propagated]
            for left in columns]
    assert all(gram[i][j] == gram[j][i] for i in range(len(gram)) for j in range(len(gram)))
    constant = gram[0][0]
    left = [[gram[i+1][j+1] - constant*int(i == j) for j in range(n)] for i in range(n)]
    right = [[gram[n+i+1][n+j+1] - constant*int(i == j) for j in range(n)] for i in range(n)]
    assert all(left[i][j] + right[i][j] == 0 for i in range(n) for j in range(n))
    hopping = [[gram[i+1][n+j+1] for j in range(n)] for i in range(n)]
    return hopping, constant
