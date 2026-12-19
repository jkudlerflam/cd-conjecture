"""Test the weak-read terminal derivative and its large-mass scaling."""
import numpy as np
from payload import profiles


def sine(n):
    x = np.arange(n+1)+1
    return -2*np.cos(np.pi*x/(n+2)), np.sqrt(2/(n+2))*np.sin(
        np.pi*np.outer(x, x)/(n+2))


def gram(t, modes, shift=0.):
    return modes @ (1/(t[:, None]+t[None, :]+shift)) @ modes.T


def derivative(n, d, shift=0.):
    """Gram of the derivative coordinates of f_0, scaled row i by d^i."""
    assert d > 4
    x, v = sine(n)
    p = v[0, 0]**2
    u = v*v[0]
    lo, hi = [], []
    for w in x:
        # Resolvent entries outside the band using the scalar path recurrence.
        def at(z):
            a = np.ones(n+2)
            a[n] = z
            for j in range(n-1, -1, -1):
                a[j] = z*a[j+1]-a[j+2]
            return (-1.)**np.arange(n+1)*a[1:]/a[0]
        lo.append(at(w-d))
        hi.append(at(w+d))
    cols = []
    for i in range(1, n+1):
        def cross(side):
            a = np.array(side).T
            return u[i]*a[i-1]+u[i-1]*a[i]
        r = cross(lo)
        c = r[0]/p
        r = np.r_[r-c*u[0], cross(hi)+c*u[0]]
        cols.append(d**i*p*r[1:])
    return gram(np.r_[x, x+d][1:]-x[0], np.array(cols), shift)


def limit(n, shift=0.):
    x, v = sine(n)
    z = (v[1:]-v[1:, 0, None]/v[0, 0]*v[0])*v[0]
    return gram(x[1:]-x[0], -v[0, 0]**2*z[:, 1:], shift)


def check(n, d, g):
    G = derivative(n, d)
    powers = d**(-np.arange(1, n+1, dtype=float))
    G = powers[:, None]*G*powers[None, :]
    target = G[::-1, :]
    def ratio(t):
        B = profiles(n, t, -d/2, True)
        return B/t**2
    test = (4*ratio(g/2)-ratio(g))/3
    err = np.linalg.norm(test-target)/np.linalg.norm(target)
    print("literal derivative", n, d, "%.3g" % err)
    assert err < 1e-6


if __name__ == "__main__":
    for n in [2, 4, 6]:
        check(n, 7., 0.002)
    for n in [2, 4, 6, 10, 16]:
        r = n//2
        q = limit(n)
        print("n", n, "rescaled Gram and Bloch errors")
        for d in [32., 128., 512.]:
            G = derivative(n, d)
            X = np.eye(n)[:r]
            Y = X[:, ::-1]*d**(2*np.arange(r)[:, None]+1-n)
            block = (X+Y)@G@(X-Y).T
            err = np.linalg.norm(block-q[:r, :r])/np.linalg.norm(q[:r, :r])
            scales = d**(-np.maximum(0, 2*np.arange(n)+1-n))
            B = scales[::-1, None]*G[::-1, :]*scales[None, :]
            L = np.zeros((n, n))
            L[r:, :r] = q[:r, :r][::-1, :]
            worst = max(np.linalg.norm(z*(B-L)-np.conj(z)*(B-L).T)
                        for z in np.exp(1j*np.linspace(0, np.pi, 21)))
            print("d %3g cross %.4g Bloch %.4g" % (d, err, worst/np.linalg.norm(L)))
