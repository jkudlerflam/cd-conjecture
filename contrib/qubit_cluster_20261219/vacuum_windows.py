"""Sufficient end lengths by exact tridiagonal elimination at a lower mass."""
from fractions import Fraction


def positive(size, mass):
    # LDL^t for mass I + Neumann - (e1+e2)(e1+e2)^t / 3.
    pivot = 0
    for j in range(size):
        entry = mass + (j > 0) + (j + 1 < size)
        if j < 2:
            entry -= Fraction(1, 3)
        if j:
            hop = Fraction(4, 3) if j == 1 else Fraction(1)
            entry -= hop**2 / pivot
        pivot = entry
        if pivot <= 0:
            return False
    return True


def cubic(x):
    return 3*x**3 + 8*x**2 - 8*x - 32


def main():
    x, y = Fraction(1), Fraction(2)
    for _ in range(64):
        mid = (x + y)/2
        if cubic(mid) < 0:
            x = mid
        else:
            y = mid
    lower = Fraction("4.44743")
    assert cubic(x) < 0 < cubic(y)
    assert lower < x*(3*x+4)/4 < y*(3*y+4)/4 < Fraction("4.44744")
    for u in ("4.44744", "4.448", "4.45", "4.5", "5", "6"):
        mass = (lower + Fraction(u))/2 - 4
        size = next(s for s in range(2, 100) if positive(s, mass))
        print(f"u={u:7s}  mass>{mass!s:13s}  R={size}")


if __name__ == "__main__":
    main()
