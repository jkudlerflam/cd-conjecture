"""Exact finite-dimensional checks for BRIDGE.md. Python standard library."""
from fractions import Fraction as Q
import random


def multiply_by_bilinear(f, i, value):
    # Multiply by exp(value * n_i) in commuting square-zero variables.
    b = 1 << i
    for mask in range(len(f)):
        if not (mask & b):
            f[mask | b] += value * f[mask]


def contract(f, i, value):
    # n_i -> n_i - P_i by Wick contraction of a single density.
    b = 1 << i
    for mask in range(len(f)):
        if mask & b:
            f[mask ^ b] -= value * f[mask]


def step(weight, c, d, D, E):
    f = list(weight)
    for i in range(len(D)):
        multiply_by_bilinear(f, i, E[i] - D[i])
    for i in range(len(D)):
        p = c[i] / (D[i] + c[i] * (E[i] - D[i])) - d[i] / E[i]
        contract(f, i, p)
    active = sum(1 << i for i, val in enumerate(d) if val)
    assert f[0]
    return [val / f[0] if mask & ~active == 0 else Q(0)
            for mask, val in enumerate(f)]


def run():
    rng = random.Random(18537)
    one, zero = Q(1), Q(0)
    c = [one, one, one, one, one, Q(3, 4), Q(1, 6)]
    d = [one, one, one, Q(3, 5), Q(1, 4), zero, zero]
    h = [one, Q(2, 3), Q(1, 12), zero, zero, zero, zero]
    bad = [*d[:2], Q(5, 7), *d[3:]]
    n = len(c)
    failures_without_nesting = 0
    for _ in range(48):
        D = [Q(rng.randint(7, 18), 9) for _ in c]
        E, F = [[x + Q(rng.randint(-6, 6), 71) for x in D] for _ in range(2)]
        if E[2] == F[2]:
            F[2] += Q(1, 79)
        # An arbitrary nonfactorized even density weight exp(V).
        f = [one] + [Q(rng.randint(-9, 9), 2027) for _ in range((1 << n) - 1)]
        ref = step(f, c, h, D, F)
        two = step(step(f, c, d, D, E), d, h, E, F)
        assert ref == two
        wrong = step(step(f, c, bad, D, E), bad, h, E, F)
        failures_without_nesting += wrong != ref
    assert failures_without_nesting == 48
    print("48 nested compositions exact, 48 nonnested controls disagree")


if __name__ == "__main__":
    run()
