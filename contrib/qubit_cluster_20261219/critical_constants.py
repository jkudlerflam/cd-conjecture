"""Enclose unbinding constants using the increasing cubic and real balls."""
from flint import arb, ctx

ctx.prec = 192


def polynomial(x):
    return x**3+x*x+5*x-3


left, right = arb(0), arb(1)
for _ in range(160):
    middle = (left+right)/2
    sign = polynomial(middle)
    if sign < 0:
        left = middle
    else:
        assert sign > 0
        right = middle
assert polynomial(left) < 0 < polynomial(right)
r = left.union(right)
h = r + 1/r - 2
d1 = (1-r*r)/2
d2 = (1-r)*(1+r*r)/2
b = d1*d1+d2*d2/(1-r*r)
Bc = b+2*(d1*d2+d2*d2*r/(1-r*r))
C = arb.pi()*h/arb(3).sqrt()
count = arb.pi()*h/(4*Bc)
rate = C*h/(4*Bc*Bc)
conversion = h/(2*(4+h))

for name, value in (
        ("h", h), ("b", b), ("B_1", Bc), ("C_3", C),
        ("binding slope magnitude", b*b/C), ("coexistence", b/C),
        ("critical density", 1/(6*C).sqrt()), ("count sine", count),
        ("count angle", count*conversion), ("q_star", rate),
        ("rate angle", rate*conversion**2)):
    assert value > 0 and value.rad() < arb("1e-40")
    print(name, value.str(34))
assert 0 in rate-count**2*4/(arb.pi()*arb(3).sqrt())
