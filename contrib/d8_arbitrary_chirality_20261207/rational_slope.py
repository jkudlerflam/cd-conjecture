"""Construct a rational exchange-to-field ratio on the analytic nonresonance ray."""

import argparse
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb


def factorial_minor_ratios(n):
    """Bareiss pivots and the two adjacent almost-principal minors at each step."""
    a = [[comb(2*i+2*j+4, 2*j+1) for j in range(n)] for i in range(n)]
    previous = 1
    pivots = []
    imbalance = [0]
    for k in range(n):
        diagonal = a[k][k]
        assert diagonal > 0
        pivots.append(Fraction(diagonal, previous))
        if k+1 < n:
            difference = a[k][k+1] - a[k+1][k]
            assert difference > 0
            imbalance.append(Fraction(difference, diagonal))
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = diagonal * a[i][j] - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = diagonal
    return pivots, imbalance


def admissible(beta, pivots, imbalance):
    n = len(pivots)
    # R_1 = 1. A zero denominator is one of the excluded controls.
    ratios = [0, 1]
    previous = current = Fraction(1)
    for _ in range(2, n+1):
        previous, current = current, current - beta**2 * previous
        if not current:
            return False
        ratios.append(previous / current)

    leading = [pivots[i] * ratios[n-i] for i in range(n)]
    pairs = combinations_with_replacement(range(n), 2)
    pure_products = {(i+j, leading[i]*leading[j]) for i, j in pairs}
    mixed_products = {(i-j, leading[i]/leading[j])
                      for i in range(n) for j in range(n) if i != j}
    h = [0] + [imbalance[r] * ratios[n-r] for r in range(1, n)] + [0]
    phase_slopes = {right-left for left, right in zip(h, h[1:])}
    return (len(pure_products) == n*(n+1)//2 and len(mixed_products) == n*(n-1)
            and len(phase_slopes) == n)


def choose_slope(n, q):
    pivots, imbalance = factorial_minor_ratios(n)
    bound = 1 + comb(n+1, 2) + 4*n*(4*n-2)*comb(n, 2)
    for trial in range(1, bound+2):
        beta = 1 + Fraction(1, q+trial)
        if admissible(beta, pivots, imbalance):
            return beta, trial, bound
    raise ArithmeticError("Exhausted the proved bound on excluded slopes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", nargs="*", type=int, default=[2, 8, 18, 32])
    parser.add_argument("--q", type=int, default=99, help="require 1 < chi/u < 1+1/q")
    args = parser.parse_args()
    if args.q < 1 or min(args.sizes) < 1:
        parser.error("q and sizes must be positive integers")
    for size in args.sizes:
        beta, trial, bound = choose_slope(size, args.q)
        print(f"n={size} chi/u={beta} trial={trial} exceptional_slope_bound={bound}")
