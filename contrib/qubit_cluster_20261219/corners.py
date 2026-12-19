"""Check the single corner multiplicities directly by an independent path sum."""
from itertools import combinations_with_replacement
import numpy as np
from angle_resonance import profile


def check(n, length, rng):
    r, _, d = profile(np.cos(.05))
    omega = np.r_[0., d[0], d[1]*r**np.arange(length+2)].cumsum()
    b = [0.] + [2*omega[j]*omega[j+1]-omega[j]*omega[j+2]-omega[j-1]*omega[j+1]
                for j in range(1, length+1)]

    def weight(x):
        return np.prod([omega[v-u+1] for u, v in zip(x, x[1:])])

    g = {x: rng.normal()+1j*rng.normal() for x in combinations_with_replacement(range(length), n)}
    direct = 0.
    for s in combinations_with_replacement(range(length), n-2):
        w = weight(s)**2
        for p in range(length):
            for j in range(1, length-p):
                a, h, l = [g[tuple(sorted(s+t))]
                           for t in ((p, p+j-1), (p, p+j), (p+1, p+j))]
                direct += w*b[j]*np.imag(a.conjugate()*h+h.conjugate()*l)
    corners = 0.
    # Include origins one step outside the support. Values there vanish,
    # but the two differences of a corner must still be accounted for.
    for x in combinations_with_replacement(range(-1, length+1), n):
        for sign in (-1, 1):
            values = {}
            for i in range(n):
                dest = x[:i]+(x[i]+sign,)+x[i+1:]
                if dest == tuple(sorted(dest)):
                    values[i] = g.get(dest, 0)-g.get(x, 0)
            for i, v in values.items():
                for j, z in values.items():
                    if i >= j or v == 0 or z == 0:
                        continue
                    spec = x[:i]+x[i+1:j]+x[j+1:]
                    corners += weight(spec)**2*sum(b[1:x[j]-x[i]+1])*np.imag(v.conjugate()*z)
    np.testing.assert_allclose(corners, direct, rtol=1e-12, atol=1e-12)
    print(n, length, f"{direct:.9f} {corners:.9f}")


if __name__ == "__main__":
    rng = np.random.default_rng(19418)
    print("N length staircase corners")
    for count in range(2, 7):
        check(count, 6, rng)
    for n in range(2, 101):
        U = np.triu(np.ones((n, n)), 1)
        spectrum = np.linalg.eigvalsh(-1j*(U-U.T))
        exact = 1/np.tan(np.pi*(2*np.arange(n)+1)/(2*n))
        np.testing.assert_allclose(spectrum[::-1], exact, rtol=1e-12, atol=1e-12)
    print("angular spectra through N=100")
