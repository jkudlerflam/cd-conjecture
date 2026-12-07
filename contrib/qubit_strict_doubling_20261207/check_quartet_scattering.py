"""Check the joint dilute scaling in the leading, number-conserving model."""

import cmath
import math


def determinant(left, right):
    return left[0] * right[1] - left[1] * right[0]


def boundary(z, hop_one, hop_two):
    """Residuals of the relative-coordinate equations at r=2 and r=3."""
    return -hop_one * z - hop_two - 2 * z**2, -hop_two * z - (2 / 3) * z**3


def like_phase(u, q):
    # Fix the pair momentum at twice the one-particle minimum.
    a = -(u**2) / 2
    b = -2 + u**2 / 4
    cosh_minus_one = a / (2 * b) - 2 * math.sin(q / 2) ** 2
    decay = 2 * math.asinh(math.sqrt(cosh_minus_one / 2))
    closed = boundary(-math.exp(-decay), a, b)
    incoming = boundary(cmath.exp(-1j * q), a, b)
    outgoing = boundary(cmath.exp(1j * q), a, b)
    reflection = -determinant(incoming, closed) / determinant(outgoing, closed)
    assert abs(abs(reflection) - 1) < 1e-12
    return cmath.phase(-reflection) / 2


def unlike_amplitudes(u, q):
    # At total momentum zero the two roots of cos(p) are -u/4 +/- sin(q).
    s = math.sin(q)
    p_plus = math.acos(-u / 4 + s)
    p_minus = math.acos(-u / 4 - s)
    incoming = boundary(cmath.exp(1j * p_plus), 2 * u, 2)
    reflected = boundary(cmath.exp(1j * p_minus), 2 * u, 2)
    transmitted = boundary(cmath.exp(-1j * p_plus), 2 * u, 2)
    denominator = determinant(reflected, transmitted)
    flux_factor = math.sqrt(math.sin(p_minus) / math.sin(p_plus))
    r = -determinant(incoming, transmitted) / denominator * flux_factor
    t = -determinant(reflected, incoming) / denominator
    assert abs(abs(r) ** 2 + abs(t) ** 2 - 1) < 2e-9
    return r, t


def main():
    print("u        density      like phase/(2q/u)  |r|/(u^2/16q)  arg(t)")
    for exponent in (8, 10, 12, 14, 16, 18):
        u = 2.0 ** -exponent
        density = u**1.3
        q = math.pi * density / 2
        delta = like_phase(u, q)
        r, t = unlike_amplitudes(u, q)
        print(f"{u:.3e}  {density:.3e}    {delta*u/(2*q):.5f}"
              f"             {abs(r)*16*q/u**2:.5f}       {cmath.phase(t):+.3e}")
    assert abs(delta * u / (2 * q) - 1) < 0.003
    assert abs(abs(r) * 16 * q / u**2 - 1) < 0.05
    assert abs(t - 1) < 1e-3


if __name__ == "__main__":
    main()
