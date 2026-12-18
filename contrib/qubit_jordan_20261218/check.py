"""Check Jordan row identities and the local divided-difference rule exactly."""
from fractions import Fraction
from itertools import combinations
from random import Random


def rows():
    rng = Random(621)
    for _ in range(250):
        g = complex(rng.randint(-3, 3), rng.randint(-3, 3))
        u, v = rng.randint(1, 90), rng.randint(1, 90)
        i, j, l, ij, il, jl, ijl = [rng.randint(-20, 20) for _ in range(7)]
        left = i-j+g*u*ij
        right = j-l+g*v*jl
        left_l = il-jl+g*u*ijl
        right_i = ij-il+g*v*ijl
        assert left+right+g*v*left_l-g*u*right_i == i-l+g*(u+v)*il
        assert left_l+right_i == ij-jl+g*(u+v)*ijl
    print("Both midpoint rows passed")


def circle(length, cutoff):
    # Only test the exact gluing and cancellations, not the derivative estimates.
    # Use a hard cutoff and arbitrary mean-zero initial data with g=1.
    previous = {(i,): Fraction(2*i-length+1) for i in range(length)}
    assert sum(previous.values()) == 0
    for n in range(2, cutoff+1):
        radius = 1 << (cutoff-n)
        assert 2*radius < length
        current = {}
        rows_tested = 0
        for t in combinations(range(length), n):
            x = None
            for i, j in combinations(range(n), 2):
                d = t[j]-t[i]
                if d > length//2:
                    d -= length
                if abs(d) > radius:
                    continue
                value = (previous[t[:i]+t[i+1:]]-previous[t[:j]+t[j+1:]])/d
                if x is None:
                    x = value
                assert x == value
                rows_tested += 1
            current[t] = x if x is not None else Fraction(0)
        previous = current
        print("n", n, "radius", radius, "consistent rows", rows_tested)


if __name__ == "__main__":
    rows()
    circle(23, 5)
