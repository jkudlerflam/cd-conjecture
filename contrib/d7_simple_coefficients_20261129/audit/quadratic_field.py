"""Arithmetic in a real quadratic field for a rational physical head cost."""
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


@dataclass(frozen=True)
class Radical:
    a: Fraction
    b: Fraction
    d: int

    def coerce(self, value):
        if isinstance(value, Radical):
            assert value.d == self.d
            return value
        return Radical(Fraction(value), Fraction(0), self.d)

    def __add__(self, other):
        other = self.coerce(other)
        return Radical(self.a + other.a, self.b + other.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Radical(-self.a, -self.b, self.d)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        z = self.coerce(other)
        return Radical(self.a*z.a + self.d*self.b*z.b, self.a*z.b + self.b*z.a, self.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = self.coerce(other)
        norm = z.a*z.a - self.d*z.b*z.b
        return self * Radical(z.a/norm, -z.b/norm, self.d)

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def __pow__(self, n):
        assert n >= 0 and isinstance(n, int)
        value = self.coerce(1)
        for _ in range(n):
            value = value * self
        return value

    def __eq__(self, other):
        z = self.coerce(other)
        return self.a == z.a and self.b == z.b

    def __gt__(self, other):
        v = self - other
        if v.b == 0:
            return v.a > 0
        if v.a >= 0 and v.b > 0:
            return True
        if v.a <= 0 and v.b < 0:
            return False
        return (v.a**2 > v.d * v.b**2) == (v.a > 0)

    def enclose(self, bits=240):
        scale = 1 << bits
        floor = isqrt(self.d*scale*scale)
        small, large = self.b*floor/scale, self.b*(floor+1)/scale
        return self.a + min(small, large), self.a + max(small, large)


def bounds(value):
    return value.enclose() if isinstance(value, Radical) else (value, value)


def approximate(value):
    lo, hi = bounds(value)
    return float((lo + hi) / 2)
