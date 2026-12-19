"""Evaluate the upper test and independently check the sign and matrix normalization."""
from angle_resonance import profile
import numpy as np


def upper(k):
    c = np.cos(2*k)
    s = np.sin(2*k)
    r, H, (a, b) = profile(c)
    B = a*a+2*a*b+b*b*(1+2*r)/(1-r*r)
    steps = int(1+np.pi/(2*np.arctan(2*abs(s)*B/H)))
    t = np.pi/(2*steps)
    alpha = -np.sign(s)*t*(2*np.arange(steps)+1)
    z = np.exp(1j*alpha)
    S = np.r_[0., np.cumsum(z.real)]
    assert min(S[1:-1]) > 0 and abs(S[-1]) < 1.e-10
    J = np.triu(np.ones((steps, steps)), k=1)
    value = H+2*s*B*(np.vdot(z, (-1j*(J-J.T))@z)).real/steps
    witness = H+4*s*B*((S[1:]+S[:-1])@z.imag)/steps
    test = H-2*abs(s)*B/np.tan(t)
    np.testing.assert_allclose([value, witness], test, atol=1.e-12)
    assert test < 0
    # Build a one-tag zero-extended contact profile and check the exact
    # first derivative of the odd energy under a common phase gradient.
    d = np.r_[a, b*r**np.arange(100)]
    f = np.cumsum(d)
    # Two ends far apart, each contributes the same squared gradient.
    v = np.r_[f, f[::-1]]
    D1 = np.linalg.norm(np.diff(np.pad(v, 1)))**2
    D2 = np.linalg.norm(np.pad(v, 2)[2:] - np.pad(v, 2)[:-2])**2
    slope = 4*(v[:-1]@v[1:] - v[:-2]@v[2:])
    np.testing.assert_allclose([slope, 2*(D2-D1)], 4*B, atol=1.e-11)
    print(f"{k:8.4f} {steps:4d} {steps*abs(s):.9f} {test:.9f}")


if __name__ == "__main__":
    print("k  first sufficient N  N|sin(2k)|  trial coefficient")
    for k in (.1, .05, -.02, .01, .003, .001, -.0005):
        upper(k)
    r, H, (a, b) = profile(1.)
    B = a*a+2*a*b+b*b*(1+2*r)/(1-r*r)
    print(f"limsup upper {np.pi*H/(4*B):.11f}")
