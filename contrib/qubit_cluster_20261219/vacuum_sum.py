"""The connected sixth-order scalar in the symmetric qubit pairing expansion."""
from itertools import product
import sympy as sp

from quartet import lam as l, match, r, entry, mu, b

Q = sp.Rational
b0 = Q(4, 3)
a = b0/b
y = -(mu+6)/2
D = 1-l**2


def phi_F():
    out = 0
    for i, j, k in product(range(2, 6), repeat=3):
        phi = match([0, i, i+j, i+j+k])[0]
        first = r(0, i)*r(i+j, i+j+k)
        out += entry(i, j, k)*(first/D**int(j >= 4)
                               +(phi-first)/(1-l**4)**int(j >= 4)
                               )/D**(int(i >= 4)+int(k >= 4))
    return sp.factor(out)


def pieces():
    f4 = -8*y*y-Q(412, 9)*y-Q(8084, 135)
    f3 = -2*a*(-4*y-Q(277, 27)-Q(17, 45)*l)
    c3 = -Q(230, 9)*y-Q(5845, 108)
    c5 = -28*y-Q(3709, 60)
    c7 = -28*y-Q(125, 2)
    d3 = -2*y-Q(83, 18)
    d5 = -2*y-5
    d7 = -Q(7, 4)
    pair = a**2*(c3+c5*l*l+c7*l**4/D+2*l*d3+2*d5*l**3/D+2*d7*l*l/D)
    excl = b0*a**3*(9+11*l*l+12*l**4/D-l*l*(1-l)*(2-l)/D**2)
    quartet = a**4*phi_F()
    return tuple(map(sp.factor, (f4, f3, pair, excl, quartet)))


if __name__ == "__main__":
    parts = pieces()
    scalar = sp.factor(sum(parts))
    print("phi F / alpha^4", phi_F())
    print("c", scalar)
    from atom_bound import critical
    for u in (sp.Float(str(float(critical())), 24), Q(9, 2), Q(5), Q(8)):
        v = 2-2*u
        t = (v+sp.sqrt(v*v-4))/2
        print("u", float(u), "parts", *[float(p.subs(l, t)) for p in parts],
              "c", float(scalar.subs(l, t)))
