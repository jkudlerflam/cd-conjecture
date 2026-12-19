"""Exact inequalities used by D24.md. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial


def bracket(term, n):
    value = sum(map(term, range(n)))
    return sorted((value, value + term(n)))


def atan(x):
    return bracket(lambda j: (-1)**j*x**(2*j+1)/(2*j+1), 32)


def cos(x):
    return bracket(lambda j: (-1)**j*x**(2*j)/factorial(2*j), 16)


def check():
    c, d = atan(F(1, 5))
    e, f = atan(F(1, 239))
    low, high = F(3141592653589793238, 10**18), F(3141592653589793239, 10**18)
    assert low < 16*c-4*f < 16*d-4*e < high
    a = {l: (2-2*cos(low/(l+1))[1], 2-2*cos(high/(l+1))[0])
         for l in range(22, 27)}
    # Delta_l = a_l - delta - l*e_b, delta = 2-mu.
    delta = [(24*a[23][i] - 23*a[24][1-i] + 25*a[24][i] - 24*a[25][1-i])/2
             for i in (0, 1)]
    eb = [(a[24][i] - delta[1-i])/24 for i in (0, 1)]
    assert 0 < delta[0] < delta[1] < 2
    assert F(-1265, 10**6) < eb[0] < eb[1] < F(-1264, 10**6)
    for l in (22, 23, 24, 25, 26):
        x, y = [10**6*(a[l][i]-delta[1-i]-l*eb[1-i]) for i in (0, 1)]
        print(l, 'defect (millionths)', float(x), float(y))
        if abs(l-24) == 1:
            assert 75 < x < y < 76
        if abs(l-24) == 2:
            assert 280 < x
    assert a[24][0] > F(1, 2**136) + F(1, 2**365)
    assert F(2, 2**20) < F(2, 10**6)
    assert 10 - 2 - 4*F(3, 2) > 0
    assert 2 + 1000*24*eb[1] + 6*F(3, 2) < -2 - 1
    # Smaller of the bounds on savings for a short edit, in millionths.
    savings = min(75-4*2, 2*(140-76-4*2), 2*75-54*2)
    assert savings == 42
    assert F(1, 2) - 2/low**2 > F(29, 100)
    assert F(29, 100)*savings > 12
    print("material savings >=", savings, "millionths, alpha*savings > 12")


if __name__ == "__main__":
    check()
