"""Check the interval identity and the two-particle scaling coefficient."""
import numpy as np
from scipy.optimize import brentq

r = brentq(lambda t:t**3+t*t+5*t-3, 0, 1, xtol=1e-15)
h = r+1/r-2
d1, d2 = (1-r*r)/2, (1-r)*(1+r*r)/2
b = d1*d1+d2*d2/(1-r*r)


def interval(f):
    q = np.diff(np.r_[0,f,0])
    m = len(q)
    M = np.linalg.norm(np.diff(q))**2+h*np.linalg.norm(q)**2
    M -= (abs(f[1])**2+abs(f[-2])**2)/3
    A, B = f[1]/(d1+d2), f[-2]/(d1+d2)
    d = np.r_[d1,d2*r**np.arange(m-1)]
    z = q-A*d+B*d[::-1]
    eta = d[-1]*(1-r)
    chi = h*(d[-2]+d[-1])/2+eta*d[0]
    rhs = h*np.linalg.norm(z)**2+np.linalg.norm(np.diff(z))**2
    rhs -= 2*eta*(A.conjugate()*z[-1]-B.conjugate()*z[0]).real
    rhs += (chi-eta*d[-1])*(abs(A)**2+abs(B)**2)-chi*abs(A-B)**2
    return abs(M-rhs)/(1+abs(M))


if __name__ == "__main__":
    rng = np.random.default_rng(19)
    err = max(interval(rng.normal(size=n)+1j*rng.normal(size=n))
              for n in range(3,201) for _ in range(5))
    assert err<1e-13
    print("interval identity relative error below 1e-13 on 990 vectors")
    print("b and b^2/h", b, b*b/h)
    print("pair prediction", 2*b*b/h)
    for delta in (0.1,0.01,0.001,0.0001):
        u = 4+h-delta
        x = brentq(lambda t:t*(3*t+4)*(t+4)**2-8*u*u*(t+2),0,3,xtol=1e-15)
        bottom = -2-x-4/(x+2)-x*(3*x+4)/2
        ratio = (4-4*u-bottom)/delta**2
        print("delta, scaled pair binding", delta, ratio)
        assert abs(ratio-2*b*b/h)<0.03*delta
