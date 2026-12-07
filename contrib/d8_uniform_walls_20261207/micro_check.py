"""Exact rational check of the sufficient cut-and-repair conditions in MICRO.md."""

from fractions import Fraction as Q


def check(target, penalty, walk, field, exchange):
    mass = 4
    period = target + 1
    gap = Q(1, 2)
    lower = (1 - 1 / (4 - 2 * walk)) / (penalty + 9) ** (2 * (target - 1))
    upper = Q(3, (penalty + 4) ** (2 * target))
    assert 2 * lower > (5 * target + 5) * upper
    kappa = 5 * upper
    strength = abs(field) + abs(exchange)
    downward = max(-field, 0) + abs(exchange)

    v = 66
    s1 = v / gap
    w2 = 12 * s1 * v
    s2 = w2 / gap
    a0 = v + 8
    a1 = 3 * a0
    b1 = 7 * (w2 * (1 + 16 * a0) + 4)
    radius = 1 / (8 * 8 * (s1 + w2 + s2))

    # An even dyadic exponent makes the upper rotation x rational as well.
    exponent = 0
    while True:
        exponent += 2
        t = Q(1, 2**exponent)
        lam = t**5
        x = Q(1, 2 ** (35 * exponent // 2))
        tail = 8 * (2 * radius * v + radius**2 * w2) * (lam / radius) ** 3
        tail += 4 * x * (16 * (mass + penalty) + 384 + Q(5120, 3) * lam)
        tail += (4 + 4 * target * strength) * lam**2 * t**2
        excess_used = 13 * tail / lam**2 + downward * period * t**2
        conditions = (
            x <= Q(1, 256),
            lam <= min(gap, radius / 2),
            2 * lam * (a1 / gap + b1) <= Q(1, 2),
            excess_used <= upper / 2,
            tail / lam**2 <= min(1, period * kappa / 4),
            downward * t**2 <= kappa / 4,
        )
        if all(conditions):
            break

    # 2F(M,M) <= 1 gives a rational majorant for the unspecified |nu|.
    nu_bound = 1 + period * kappa
    minimum_length = max(3 * period, 8 * (nu_bound + w2 + 1) / kappa)
    compatible_length = period * (-(-minimum_length // period))
    print(f"M={target}, D={penalty}, w={walk}, u={field}, chi={exchange}")
    print(f"  t=2^-{exponent}, fraction of B spent approximately {float(excess_used / upper):.6g}")
    print(f"  sufficient compatible minimum length {compatible_length}")


if __name__ == "__main__":
    for target in (4, 13):
        check(target, 8 * target, Q(1), Q(1, 8), Q(1, 8))
