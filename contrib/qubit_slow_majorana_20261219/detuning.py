"""Scaled detuning equation and a finite resolution of the identity."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

pi = math.pi
s = 2/pi


def integral(logv, power=0):
    if logv > 0:
        # In the original angle resolve the narrow x peak at large v.
        v = math.exp(logv)
        def angular(k):
            c = math.cos(k)
            r = math.hypot(math.sin(k), v*c)
            return c*c/r * (v*c/(r+math.sin(k)))**power
        return quad(angular, 0, pi/2, epsabs=1e-13, epsrel=1e-13)[0]
    # tan k = v sinh x. Exponential tail even for very small v.
    def f(x):
        t = math.exp(logv)*math.sinh(x)
        return math.exp(-power*x)/(1+t*t)**1.5
    return quad(f, 0, max(-logv, 0)+24, epsabs=1e-13, epsrel=1e-13,
                points=[max(-logv, 0)])[0]


def response(tau):
    a = abs(tau)
    if a == 0:
        return 2*s/pi, 0., s, s*s/pi
    logv = brentq(lambda x: integral(x)-pi*pi*a/4, -100, 50, xtol=1e-14)
    z = a*math.exp(logv)
    d = pi*z/2
    # Use stationarity in F - s*a - pi*z*z/4 to avoid cancellation.
    gain = s*z*z/(2*a)*integral(logv, 2)
    b = math.copysign(s + (gain - d*d/pi)/a, -tau)
    direct = s*quad(lambda k: math.hypot(tau*math.sin(k),z*math.cos(k)),
                    0, pi/2, epsabs=1.e-12, epsrel=1.e-12)[0]
    assert abs(pi*z*z/4-direct+s*a+gain) < 1.e-10
    return z, b, d, gain


def resolution(M):
    N = 2*M+2
    x = 2*pi*np.arange(N)/N-pi
    m = np.arange(1,M+1)
    a = np.sqrt(2/(M+1))*np.sin(m*pi/(M+1))
    delta = np.linspace(-1,1,401)[:,None] - x
    weights = np.abs((np.exp(1j*delta[:,:,None]*m)@a))**2/N
    assert np.max(abs(weights.sum(axis=1)-1)) < 1.e-13
    assert np.max(abs((weights*np.exp(1j*delta)).sum(axis=1)
                      - np.cos(pi/(M+1)))) < 1.e-13
    return (weights*delta**2).sum(axis=1).max()*M*M


if __name__ == "__main__":
    print("tau   z*               b*                d*              gain          z*/tail")
    for t in (0,.01,.1,1/pi, .5,1.,2.,3.,4.,8.,12.):
        z,b,d,gain = response(t)
        ratio = z/(4*t*math.exp(-pi*pi*t/4-1)) if t else float("nan")
        print(f"{t:5.3f} {z:.10e} {b: .10e} {d:.10e} {gain:.7e} {ratio:.8f}")
    np.testing.assert_allclose(response(1/pi)[:3], [1/pi, -.5, .5])
    for n in (1,2,4,8,16,32,64):
        print("M",n,"grid max M^2 variance",f"{resolution(n):.7f}")
