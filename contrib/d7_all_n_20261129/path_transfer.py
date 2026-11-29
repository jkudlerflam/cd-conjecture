"""Exact leading hopping of the real seven-state path carrier.

All public matrices use rows and columns in the physical payload order.
The full Gram has both physical endpoint distances 0 through n. The only
linear solve has dimension 2(n+1). Standard-library rational arithmetic.
"""

import argparse
from fractions import Fraction
import json
from math import lcm
from pathlib import Path


def multiply(left, right):
    """Polynomial product in ascending powers."""
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return result


def path_polynomials(vertices, mass, hopping):
    """Return all det(sI+C_j), using the continuant recurrence."""
    polynomials = [[1]]
    for j in range(1, vertices + 1):
        current = multiply([mass, 1], polynomials[-1])
        if j >= 2:
            for i, coefficient in enumerate(polynomials[-2]):
                current[i] -= hopping**2 * coefficient
        if current[0] <= 0:
            raise ValueError("The carrier must be positive definite (failed leading principal minor).")
        polynomials.append(current)
    return polynomials


def solve_rational(rows, rhs):
    """Exact linear solution by row denominator clearing and Bareiss elimination."""
    size = len(rows)
    matrix = []
    for row, target in zip(rows, rhs):
        augmented = [*row, target]
        denominator = lcm(*(value.denominator for value in augmented))
        matrix.append([int(value * denominator) for value in augmented])
    previous_pivot = 1
    for k in range(size - 1):
        pivot_row = next((i for i in range(k, size) if matrix[i][k]), None)
        if pivot_row is None:
            raise ArithmeticError("Singular moment system.")
        if pivot_row != k:
            matrix[k], matrix[pivot_row] = matrix[pivot_row], matrix[k]
        pivot = matrix[k][k]
        for i in range(k + 1, size):
            multiplier = matrix[i][k]
            for j in range(k + 1, size + 1):
                value = pivot * matrix[i][j] - multiplier * matrix[k][j]
                quotient, remainder = divmod(value, previous_pivot)
                if remainder:
                    raise ArithmeticError("Nonexact division in fraction-free elimination.")
                matrix[i][j] = quotient
            matrix[i][k] = 0
        previous_pivot = pivot
    solution = [Fraction(0)] * size
    for i in reversed(range(size)):
        residual = matrix[i][-1] - sum(matrix[i][j] * solution[j] for j in range(i + 1, size))
        solution[i] = Fraction(residual, matrix[i][i])
    return solution


def full_gram(n, mass=2, hopping=1):
    """G[p][q] at endpoint distances p,q=0,...,n for exact rational parameters."""
    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer.")
    mass, hopping = Fraction(mass), Fraction(hopping)
    if hopping <= 0:
        raise ValueError("Use positive hopping in the real-carrier gauge.")
    vertices = n + 1
    paths = path_polynomials(vertices, mass, hopping)
    denominator = multiply(paths[-1], paths[-1])
    degree = 2 * vertices
    equations = [[denominator[2*k-i] if 0 <= 2*k-i <= degree else 0
                  for k in range(degree)] for i in range(degree)]
    target = [0] * (degree - 1) + [Fraction((-1)**(degree - 1), 2)]
    even_moments = solve_rational(equations, target)
    companion_gram = [[0 if (i+j) % 2 else (-1)**i * even_moments[(i+j)//2]
                       for j in range(degree)] for i in range(degree)]
    numerators = []
    for p in range(vertices):
        polynomial = paths[n - p]
        numerators.append([hopping**(2*p) * value for value in multiply(polynomial, polynomial)])
    left = [[sum(a*b for a, b in zip(row, numerator)) for row in companion_gram]
            for numerator in numerators]
    return [[sum(a*b for a, b in zip(row, numerator)) for numerator in numerators] for row in left]


def hopping_matrix(n, mass=2, hopping=1):
    """Return T_ij = -G[n-i,j] for the n active conversions."""
    gram = full_gram(n, mass, hopping)
    return [[-gram[n-i][j] for j in range(n)] for i in range(n)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, nargs="+", required=True)
    parser.add_argument("--mass", type=Fraction, default=Fraction(2))
    parser.add_argument("--hopping", type=Fraction, default=Fraction(1))
    parser.add_argument("--include-full-gram", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    members = []
    for n in args.n:
        gram = full_gram(n, args.mass, args.hopping)
        member = {"n": n, "solve_dimension": 2*(n+1),
                  "T": [[str(-gram[n-i][j]) for j in range(n)] for i in range(n)]}
        if args.include_full_gram:
            member["full_gram"] = [[str(value) for value in row] for row in gram]
        members.append(member)
    output = {"model": "d=7 real path pair; leading hopping in weak energy units",
              "mass": str(args.mass), "hopping": str(args.hopping), "members": members}
    serialized = json.dumps(output, indent=2) + "\n"
    if args.output is None:
        print(serialized, end="")
    else:
        args.output.write_text(serialized)


if __name__ == "__main__":
    main()
