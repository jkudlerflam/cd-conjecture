"""Dyadic enclosures of the near-threshold four-state spacing test."""
from fractions import Fraction as Q


def bound(m, length, bits=60):
    den = 1 << bits
    lo, hi = 0, den
    # Sign of det(h_l + z/den). There is only one negative orbital.
    def sign(z):
        x = 2 * den + z
        prev, curr = m, m*x - (m + 3)*den
        for _ in range(1, length):
            prev, curr = curr, x * curr - (prev << (bits * 2))
        return curr

    assert sign(lo) < 0 < sign(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    return Q(lo, den), Q(hi, den)


def test(m):
    a, b, c = [bound(m, i) for i in (m-1, m, m+1)]
    s_min, s_max = (c[0]-a[1])/2, (c[1]-a[0])/2
    h_min = (2*b[0]-a[1]-c[1])/4
    mu_min, mu_max = b[0]-(m+1)*s_max, b[1]-(m+1)*s_min
    centre = (mu_min + mu_max)/2
    width = (m+1)*h_min - (mu_max - mu_min)/2
    assert h_min > 0 and width > 0 and s_min > h_min
    assert centre - width >= m*h_min
    print(f"{m:4d} {float(centre*m*m):.8f} {float(width*m**3):.8f}"
          f" {float(h_min*m**4):.8f}")


if __name__ == "__main__":
    print("m    m^2*centre m^3*radius m^4*margin")
    for m in (4, 8, 16, 32, 64, 128, 256, 512, 1024):
        test(m)
