"""Exact zero-read spacing checks and example detuning intervals."""

from fractions import Fraction as Q


def returns(m, limit):
    p, q = 1 / (m + 1), 1 / m
    f = [None]
    for k in range(1, limit + 1):
        p = 1 / (m - p)
        f.append(p + 1 / (m + 1 - q))
        q = 1 / (m - q)
    l = [1, m + 1]
    for k in range(1, limit + 1):
        l.append(m*l[-1] - l[-2])
        if k > 1:
            assert f[k] - f[k - 1] == (m + 3) / (l[k] * l[k + 1])
    return f


def bounds(f, n):
    slope = (f[n + 1] - f[n - 1]) / 2
    gap = (2*f[n] - f[n + 1] - f[n - 1]) / 2
    nu = f[n] - slope * (n + 3)
    assert slope > gap > 0 and nu > 0
    for k in range(1, len(f)):
        assert nu - f[k] + (k + 3)*slope >= gap*abs(k - n)
    return nu, gap


if __name__ == "__main__":
    print("n     half-width m=4   half-width m=2+2/n^2    n^3 gap (latter)")
    f = returns(Q(4), 256)
    for n in range(2, 256, 2):
        nu, gap = bounds(f, n)
        if n <= 20 or n in (32, 64, 128, 254):
            close = returns(2 + Q(2, n*n), 2*n)
            _, g = bounds(close, n)
            print(f"{n:3} {float(gap*(n + 3)):16.5e} {float(g*(n + 3)):22.6e} {float(g*n**3):14.7f}")
