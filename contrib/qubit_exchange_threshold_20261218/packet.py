"""Exact two-particle infinite-line expectation using the original diagonal."""
from fractions import Fraction

steps, cells = 40, 800
amplitude = {}
for u in range(cells):
    for j in range(steps):
        amplitude[4*u, 4*u+5+4*j] = 10*(steps-j)
        amplitude[4*u+1, 4*u+8+4*j] = 17*(steps-j)
norm = sum(x*x for x in amplitude.values())
energy30 = 0
for (x, y), a in amplitude.items():
    assert x % 4 != y % 4 and {x % 4, y % 4} == {0, 1}
    # Original diagonal 2N + V(5), in units of t/30.
    energy30 += (120 + 100*(y-x == 5))*a*a
    for dest in ((x+4, y), (x, y+4)):
        energy30 -= 60*a*amplitude.get(dest, 0)
    if y-x == 5:
        for dest in ((x+1, x+8), (x-3, x+4)):
            energy30 -= 102*a*amplitude.get(dest, 0)  # -2 * (17/10) * 30
value = Fraction(energy30, 30*norm)
assert value < 0
print("J/t=17/10, support", len(amplitude), "states, energy/t", value)
