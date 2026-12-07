"""Full-Fock projection of the literal seven-state WR1 member, n=6 or 7.

Unscaled weights are exact coefficients in the power basis of a single
real algebraic number. The checker enumerates each open W cell, then
compares the five projected operators with their fermionic second
quantizations, including every spectator-bit pattern.
"""
from fractions import Fraction
from itertools import product
from math import isqrt


def clock(n, bits=384):
    den = 1 << bits
    if n == 6:
        # theta=sqrt(2); multiplication by 16 clears the denominators.
        lo = Fraction(isqrt(2 * den**2), den)
        hi = lo + Fraction(1, den)
        assert lo*lo < 2 < hi*hi
        half = [(2, -1), (2, 0), (2, 1)]
        return half + [(4, 0)] + half[::-1], 16, (lo, hi)
    if n == 7:
        # theta=2 cos(2 pi/9) is the unique root in (3/2, 7/4)
        # of theta^3 - 3 theta + 1. Here 18*w_j=2-2cos(2(j+1)pi/9).
        lo, hi = Fraction(3, 2), Fraction(7, 4)
        def f(x):
            return x**3 - 3*x + 1
        for _ in range(bits):
            mid = (lo+hi)/2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        assert f(lo) < 0 < f(hi)
        half = [(2, -1, 0), (4, 0, -1), (3, 0, 0), (0, 1, 1)]
        return half + half[::-1], 18, (lo, hi)
    raise ValueError("Use n=6 or n=7.")


def profiles(clock_numerators):
    n = len(clock_numerators)-1
    zero = (0,) * len(clock_numerators[0])
    def weight(first, last):
        return tuple(map(sum, zip(zero, *clock_numerators[first:last])))
    left = [weight(i+1, n+1) for i in range(n)]
    ll = [weight(i+2, n+1) for i in range(n-1)]
    rr = [weight(0, i+1) for i in range(n-1)]
    return {"N": [weight(0, n+1)] * n, "NL": left, "WR1": clock_numerators[:n],
            "LL": ll, "RR": rr}


def literal_fock_check(n):
    nums, den, _ = clock(n)
    expected = profiles(nums)
    assert expected["N"][0] == (den,) + (0,) * (len(nums[0])-1)
    literal = {key: {} for key in expected}
    fock = {key: {} for key in expected}

    def accumulate(matrix, row, col, weight):
        key = (row, col)
        old = matrix.get(key, (0,)*len(weight))
        matrix[key] = tuple(a+b for a, b in zip(old, weight))

    for bits in product((0, 1), repeat=n):
        for h, weight in enumerate(nums):
            word = ([f"L{v}" for v in bits[:h]] + ["W"] +
                    [f"R{v}" for v in bits[h:]])
            assert word[0] in ("L0", "L1", "W") and word[-1] in ("R0", "R1", "W")
            for letter in word:
                if letter in ("L1", "R1"):
                    accumulate(literal["N"], bits, bits, weight)
                if letter == "L1":
                    accumulate(literal["NL"], bits, bits, weight)
            for j, (left, right) in enumerate(zip(word, word[1:])):
                if (left, right) == ("W", "R1"):
                    accumulate(literal["WR1"], bits, bits, weight)
                if (left, right) in (("L0", "L1"), ("R0", "R1")):
                    after = word[:j] + [right, left] + word[j+2:]
                    row = tuple(int(letter[1]) for letter in after if letter != "W")
                    accumulate(literal[left[0]*2], row, bits, weight)
        for i, occupied in enumerate(bits):
            if occupied:
                for key in ("N", "NL", "WR1"):
                    accumulate(fock[key], bits, bits, expected[key][i])
            if bits[i:i+2] == (0, 1):
                row = bits[:i] + (1, 0) + bits[i+2:]
                for key in ("LL", "RR"):
                    accumulate(fock[key], row, bits, expected[key][i])
    assert literal == fock
    return {"n": n, "physical_clock_words_checked": (n+1) << n,
            "payload_dimension": 1 << n, "clock_denominator": den,
            "clock_numerators_in_ascending_power_basis": nums,
            "profile_numerators": expected,
            "equal_nonzero_projected_entries": {k: len(v) for k, v in fock.items()}}


if __name__ == "__main__":
    import json
    print(json.dumps([literal_fock_check(n) for n in (6, 7)], indent=2))
