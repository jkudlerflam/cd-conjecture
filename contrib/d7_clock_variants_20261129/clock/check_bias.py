"""Exact finite checks for the shared-active endpoint potential."""

from fractions import Fraction as Q
from itertools import product
import json

from check_rungs import certificate, cross_gram


def literal_bias_check():
    """Enumerate all bit words and possible terminal letters of the preceding cell."""
    left_data = ("L0", "L1")
    active_heads = ("A", "B")
    previous_terminal = ("R0", "R1", "W", "A", "B")
    contexts = 0
    for n in range(5):
        for bits in product(("0", "1"), repeat=n):
            for j in range(n+1):
                for head in ("W", "A", "B"):
                    cell = ["L"+bit for bit in bits[:j]] + [head] + ["R"+bit for bit in bits[j:]]
                    for previous in previous_terminal:
                        word = [previous] + cell
                        actual = sum(l in left_data and h in active_heads for l, h in zip(word, word[1:]))
                        assert actual == int(j > 0 and head in active_heads)
                        contexts += 1
    return contexts


def leading_moments(diagonal):
    """Integral of the shortest left and right filters with unit path edges.

    Each filter is a convolution of exponentials. Its ODE, integrated by
    parts against the other filter, gives a triangular exact recurrence.
    """
    left = [rate for rate in diagonal[::-1] for _ in range(2)]
    right = [rate for rate in diagonal for _ in range(2)]
    table = [[Q(0) for _ in right] for _ in left]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            numerator = Q(i == j == 0)
            if i:
                numerator += table[i-1][j]
            if j:
                numerator += table[i][j-1]
            table[i][j] = numerator / (a+b)
    return [[table[i][j] for j in range(1, len(right), 2)] for i in range(1, len(left), 2)]


def leading_minors(matrix):
    """Leading determinants by exact elimination without row permutations."""
    a = [row.copy() for row in matrix]
    determinant = Q(1)
    result = []
    for i in range(len(a)):
        determinant *= a[i][i]
        assert determinant > 0
        result.append(str(determinant))
        for j in range(i+1, len(a)):
            factor = a[j][i] / a[i][i]
            for k in range(i+1, len(a)):
                a[j][k] -= factor * a[i][k]
    return result


def main():
    mass, walk, bias = Q(2), Q(1, 4), Q(1, 2)
    records = []
    for n in (3, 4):
        diagonal = [mass] + [mass+bias]*n
        moment = leading_moments(diagonal)
        gram = cross_gram(n, mass, walk, active_left_cost=bias)
        records.append(dict(n=n, active_diagonal=list(map(str, diagonal)),
                            left_right_moment_leading_minors=leading_minors(moment),
                            sturm=certificate(gram, Q(1), Q(1, 2), Q(1))))
    print(json.dumps(dict(vacuum_walk=1, active_walk=str(walk), active_left_cost=str(bias),
                          physical_projectors=["L0 A","L0 B","L1 A","L1 B"],
                          exact_bit_context_checks=literal_bias_check(),
                          cases=records), indent=2))


if __name__ == "__main__":
    main()
