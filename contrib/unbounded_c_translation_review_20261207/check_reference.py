"""Check a physical marker correlation in a filled, finite free-fermion sea."""

from cmath import exp
from itertools import combinations
from math import isclose, pi, prod, sin


def check_ring(length, particles, period):
    """Mark every period-th particle and average its offset in the material word."""
    assert particles % period == 0
    roots = [exp(2j * pi * k / period) for k in range(1, period)]
    counts = [[0j] * (length + 1) for _ in roots]
    density_pairs = [0.0] * length
    marker_pairs = [0.0] * length
    total_weight = 0.0

    # The Slater determinant of consecutive momenta is a Vandermonde.
    for occupied in combinations(range(length), particles):
        weight = prod(
            4 * sin(pi * (y - x) / length) ** 2 for x, y in combinations(occupied, 2)
        ) / length**particles
        total_weight += weight
        if occupied[0] == 0:
            for site in occupied:
                density_pairs[site] += weight
        for offset in range(period):
            marked = occupied[offset::period]
            if marked[0] == 0:
                for site in marked:
                    marker_pairs[site] += weight / period

        n = 0
        for size in range(length + 1):
            for z, chi in zip(roots, counts):
                chi[size] += weight * z**n
            n += size in occupied

    assert isclose(total_weight, 1.0, abs_tol=2e-12, rel_tol=0.0)
    error = 0.0
    for r in range(1, length):
        predicted = density_pairs[r]
        for z, chi in zip(roots, counts):
            predicted += z * (chi[r + 1] - 2 * chi[r] + chi[r - 1]) / (z - 1) ** 2
        error = max(error, abs(predicted / period**2 - marker_pairs[r]))
    assert error < 2e-12, error
    print(f"L={length} N={particles} b={period}   max pair error {error:.2e}")


if __name__ == "__main__":
    for period in (2, 3, 6):
        check_ring(length=12, particles=6, period=period)
