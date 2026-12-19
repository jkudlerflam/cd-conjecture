"""Free spin-torus check with an occupied spectator, mixed slopes and two twists."""
import numpy as np
from math import pi

# Two partially full orbitals plus one flat spectator.
# Dispersion c*(cos(width)-cos(k-centre)). Both arcs avoid the -pi cut.
modes = [(1.15, .75, .47), (.81, -1.2, .69)]
levels = np.array([(q+sign*w, sign, c*np.sin(w))
                   for c, q, w in modes for sign in [-1, 1]])


def exact(J, aspect, alpha, spectator):
    ef = -2*spectator+sum(c*(w*np.cos(w)-np.sin(w))/pi for c, _, w in modes)
    z = 0j
    for parity in (0, 1):
        k = 2*pi*(np.arange(J)+(1-parity)/2)/J
        e = np.r_[np.hstack([c*(np.cos(w)-np.cos(k-q)) for c, q, w in modes]),
                  np.full(J, 2-4*spectator)]
        n = int((e < 0).sum())
        E = J*(e[e < 0].sum()-J*ef)
        rho = np.exp(-aspect*J*abs(e)+2j*alpha*np.where(e < 0, -1, 1))
        z += .5*np.exp(-aspect*E + 2j*alpha*n)*(
            np.prod(1+rho)+(-1)**(n-parity)*np.prod(1-rho))
    return z


def approx(J, aspect, alpha, baseline):
    k, signs, v = levels.T
    offset = J*k*signs/(2*pi)
    offset[0] += J*baseline
    osc = np.exp(pi*aspect*sum(v)/12)/np.prod(
        1-np.exp(-2*pi*aspect*v[:, None]*np.arange(1, 101)))
    z = 0j
    for parity in (0, 1):
        m = np.floor(offset[:, None])+np.arange(-16, 17)+.5*parity
        p = np.exp(-pi*aspect*v[:, None]*(m-offset[:, None])**2+2j*alpha*m)
        z += .5*(np.prod(p.sum(axis=1)) +
                 (-1)**parity*np.prod((p*np.exp(1j*pi*m)).sum(axis=1)))
    return z*osc


def test(J):
    err = missing = 0.
    for spectator in (0, 1):
        for alpha in (0., pi/(2*J), .34, 1.09, pi/2):
            for aspect in (.4, 1.3):
                b = exact(J, aspect, 0., spectator).real
                f = exact(J, aspect, alpha, spectator)
                err = max(err, abs(approx(J, aspect, alpha, spectator)-f)/b)
                if spectator:
                    missing = max(missing, abs(approx(J, aspect, alpha, 0)-f)/b)
    print(f"J={J} max normalized error {err:.6g} omitting filled spectator {missing:.6g}")
    ratio = (approx(J, 1.3, 0., 0)/approx(J, 1.3, 0., 1)).real
    print(f"  no insertion at aspect 1.3, predicted omit/include ratio {ratio:.7f}")
    if J % 2 == 0:
        assert abs(ratio-1) < 1e-10
    assert err*J < 20 and missing > 1.


if __name__ == '__main__':
    for size in (128, 129, 512, 513, 2048, 2049):
        test(size)
