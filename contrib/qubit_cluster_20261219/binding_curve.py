"""Check the limiting droplet quadratures and invert prescribed fractions."""
from math import cosh, pi, sinh, sqrt, tanh
from scipy.integrate import quad
from scipy.optimize import brentq

r = brentq(lambda x: x**3 + x*x + 5*x - 3, 0., 1., xtol=2e-15)
h = r + 1/r - 2
b = ((1-r*r)/2)**2 + ((1-r)*(1+r*r)/2)**2/(1-r*r)
C3 = pi*h/sqrt(3)
k = sqrt(C3/h)
p0 = b/C3
v = b*b/C3


def fraction(a):
    return 1-tanh(k*a)/(k*a)


def check(a):
    def p(y):
        return p0*(1-cosh(2*k*(y-a/2))/cosh(k*a))

    def xi(y):
        return -p0*k*sinh(2*k*(y-a/2))/cosh(k*a)

    def cost(y):
        return h*xi(y)**2 + C3*p(y)**2

    exact = -v*fraction(a)
    dual = -quad(cost, 0, a, epsabs=1e-13, epsrel=1e-12)[0]/a
    trial = quad(lambda y: cost(y)-2*b*p(y), 0, a, epsabs=1e-13, epsrel=1e-12)[0]/a
    assert max(abs(exact-dual), abs(exact-trial)) < 2e-12
    print("a=%6.2f dual/trial/exact %+.12f %+.12f %+.12f" % (a, dual, trial, exact))


if __name__ == "__main__":
    print("v=%.12f kappa=%.12f shift=%.12f" % (v, k, 4*v**1.5/(3*pi*sqrt(h)*p0)))
    for a in (.01, .1, .5, 1., 2., 10., 100.):
        check(a)
    for f in (.1, .25, .5, .75, .9, .95, .99):
        a = brentq(lambda x: fraction(x)-f, 1e-6, 1e3)
        print("fraction %.2f a=%.10f" % (f, a))
