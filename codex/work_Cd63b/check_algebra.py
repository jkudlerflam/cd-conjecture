"""Exact rational cross-check of the hand certificate in PROOF.md."""

from fractions import Fraction as F


def poly(u, z):
    # u = t - 1, z = d/(1-d). The transformed polynomial has degree
    # at most four in u and three in z.
    t, d = 1 + u, z / (1 + z)
    h = t*t + 2*d*t + 1
    value = t * (2 + t/(t+d) - 4*t*t/h)
    return (1+z)**3 * (t+d) * h * (33 + 25*d - 32*value)


def arithmetic():
    # Interpolation at five by four distinct rationals verifies every
    # coefficient of the bivariate identity without symbolic packages.
    for i in range(5):
        u = F(i)
        P0 = 32*u**4 + 161*u**3 + 195*u**2 + 68*u + 2
        P1 = 96*u**4 + 380*u**3 + 375*u**2 + 54*u - 4
        P2 = 96*u**4 + 277*u**3 + 112*u**2 - 136*u + 24
        P3 = 32*u**4 + 58*u**3 - 68*u**2 - 72*u + 80
        for j in range(4):
            z = F(j)
            assert poly(u, z) == P0 + z*(P1 + z*(P2 + z*P3))
        factor = (16*u + F(71, 3))*(u - F(5, 6))**2 + u/3 + F(385, 108)
        assert P3 == 2*(u+2)*factor
    assert 385 > 3*108
    v = F(3, 10)
    assert 277*3*v*v - 136 >= -62 and 24 - 277*2*v**3 >= 9
    assert 62**2 < 4*112*9
    v = F(1, 3)
    assert 2 - 4*v + 12*v**3 > 0
    # arctan(1/2)+arctan(1/3)=pi/4, bracketed by alternating sums.
    def bound(n):
        return 4 * sum(F((-1)**k, (2*k+1)*b**(2*k+1))
                       for k in range(n) for b in (2, 3))
    assert F(25, 8) < bound(4) < bound(5) < F(22, 7)
    assert F(56, 25)**2 > 5
    assert F(89**2, 200) < F(2, 5)*32*F(25, 8)
    assert F(33, 32) + (F(25, 32) - F(2, 3))**2/(4*F(33, 64)) < F(25, 24)
    assert F(2, 3)*(62 - F(50, 9))/(32*F(25, 8)) < F(2, 5)
    assert F(7, 5)**2 < 2 < F(10, 7)**2
    assert 2*F(10, 7)*F(22, 7) + 4*(F(10, 7)-1) < 11
    assert F(15, 2)*F(10, 7)*F(22, 7) + 4*(F(10, 7)-1) < 36
    print("Exact polynomial identities and rational bounds passed.")


if __name__ == "__main__":
    arithmetic()
