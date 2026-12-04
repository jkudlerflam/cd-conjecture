"""Count positive and negative pivots of the shifted form by integer elimination."""
import argparse
from math import atan, comb, pi, sinh


def leading_inertias(size):
    # Twice the symmetric form, so the input and Bareiss pivots are integers.
    matrix = [
        [comb(2*i + 2*j + 4, 2*i + 3) + comb(2*i + 2*j + 4, 2*j + 3)
         for j in range(size)]
        for i in range(size)
    ]
    previous = 1
    positive = 0
    for k in range(size):
        pivot = matrix[k][k]
        if pivot == 0:
            raise ArithmeticError(f"zero leading minor at size {k + 1}")
        positive += (pivot > 0) == (previous > 0)
        yield k + 1, positive, k + 1 - positive
        for i in range(k + 1, size):
            for j in range(i, size):
                numerator = pivot*matrix[i][j] - matrix[k][i]*matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("nonexact Bareiss division")
        previous = pivot


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=[8, 16, 24, 32, 48, 64, 70])
    args = parser.parse_args()
    if min(args.sizes) < 1:
        parser.error("sizes must be positive")
    requested = set(args.sizes)
    for n, pos, neg in leading_inertias(max(requested)):
        if n in requested:
            print(f"n={n} positive={pos} negative={neg} signature={pos-neg}")
    fraction = 2*atan(sinh(pi/2))/pi
    print(f"limiting signature fraction: {2*fraction-1:.12f}")
