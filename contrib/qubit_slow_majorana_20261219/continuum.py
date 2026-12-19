"""Compare the folded lattice generator in the x gauge with H_sigma."""
import numpy as np


def evolution(h, a):
    w, v = np.linalg.eigh(h)
    return (v*np.exp(1j*a*w)) @ v.conj().T


def check():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    z0 = 4/np.pi**2
    prev = None
    for r in (16, 32, 64, 128, 256):
        n = 8*r
        j = np.arange(n)
        rho = (-1)**(j*(j-1)//2)
        shift = lambda f, s: np.roll(f, -s, axis=0)
        gen, prop = 0., 0.
        for index in (-3, -1, 0, 2):
            k = index*2*np.pi/8
            packets = (np.sqrt(2/n)*rho*np.exp(1j*k*j/r))[:, None]*np.eye(2)[j % 2]
            da = 2*(shift(packets, 1)-shift(packets, -1))
            d = 2*((-1)**j)[:, None]*(shift(packets, 1)+shift(packets, -1))
            for m in (-.75, 0., .625):
                for sign in (-1, 1):
                    applied = 1j*(m*da-sign*z0*r*d)
                    folded = packets.conj().T @ applied
                    target = 4j*m*z@x+4*sign*z0*k*x
                    squared = 16*(m*m+z0*z0*k*k)*np.eye(2)
                    assert np.linalg.norm(target@target-squared) < 1e-12
                    assert np.linalg.norm(applied-packets@folded) < 1e-11
                    gen = max(gen, np.linalg.norm(folded-target, 2))
                    for a in (-1., .25, 2.):
                        prop = max(prop, np.linalg.norm(evolution(folded, a)
                                                        - evolution(target, a), 2))
        if prev is not None:
            assert np.all(np.array([gen, prop]) < .26*prev)
        prev = np.array([gen, prop])
        print("R %3d  generator %.6g  propagator %.6g" % (r, gen, prop))


if __name__ == "__main__":
    check()
