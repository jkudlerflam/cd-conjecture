"""Scaled free energy, response and entropy in the thermal window."""
import math
from scipy.integrate import quad
from scipy.optimize import brentq
from detuning import response

pi = math.pi
s = 2/pi


def integrate(f):
    return quad(f, 0, pi/2, epsabs=1.e-12, epsrel=1.e-12)[0]


def ratio(tau, z, theta):
    def f(k):
        r = math.hypot(tau*math.sin(k), z*math.cos(k))
        u = math.tanh(2*r/theta)/r if r else 2/theta
        return s*math.cos(k)**2*u
    return integrate(f)


def critical(tau):
    return brentq(lambda t: ratio(tau, 0, t)-pi/2, 1.e-8, 1., xtol=1.e-14)


def thermal(tau, theta):
    z = 0.
    if ratio(tau, 0, theta) > pi/2:
        z = brentq(lambda x: ratio(tau, x, theta)-pi/2, 0., 1.)
    def u(k):
        return 2*math.hypot(tau*math.sin(k), z*math.cos(k))/theta
    def logc(x):
        return x+math.log1p(math.exp(-2*x))
    energy = pi*z*z/4-theta/pi*integrate(lambda k: logc(u(k)))
    def entropy(x):
        a = math.exp(-2*x)
        return math.log1p(a)+2*x*a/(1+a)
    ent = integrate(lambda k: entropy(u(k)))/pi
    return energy,z,ent


if __name__ == "__main__":
    assert abs(critical(0)-s) < 1.e-12
    print(" tau  theta_c      theta_c/z0  theta/theta_c  E_theta        z*            S")
    for a in (0.,.1,1/pi,.5,1.,2.,3.):
        c = critical(a)
        for factor in (.5, .99, 1.01, 2):
            t = c*factor
            e,z,S = thermal(a,t)
            assert (factor < 1) == (z>0)
            step = 1.e-5*t
            minus = thermal(a,t-step)[0]
            plus = thermal(a,t+step)[0]
            assert abs(S+(plus-minus)/(2*step)) < 2.e-7
            print(f"{a:5.3f} {c:.9f}  {c/response(a)[0]:.8f}     {factor:4.2f}"
                  f"       {e: .10f}  {z:.10f}  {S:.10f}")
    print("theta  S/theta at tau=0")
    for t in (.1,.05,.01,.001):
        print(t, f"{thermal(0,t)[2]/t:.9f}")
    print("limit", f"{pi/(24*response(0)[0]):.9f}")
