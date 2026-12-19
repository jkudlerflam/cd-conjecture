"""Fourier gradient and even commutator checks, independent of the gap proof."""
import numpy as np


def kernel():
    n = 1 << 16
    k = np.arange(n//2)*(2*np.pi/n)
    for u in (0, 1, 8, 64, 512):
        q = 2*np.fft.ifft(np.exp(-4*u*np.sin(k)), n=n)
        b = q*q - np.roll(q, 1)*np.roll(q, -1)
        diff = b + np.roll(b, -1)
        rhs = q*(q-np.roll(q, -2))+np.roll(q, -1)*(np.roll(q, -1)-np.roll(q, 1))
        assert np.max(abs(diff-rhs)) < 1e-14
        print(u, 'scaled sums %.8g %.8g' % ((1+u)*sum(abs(b)), (1+u)**2*sum(abs(diff))))


def clifford():
    n = 12
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    ops = []
    z = np.eye(1)
    for j in range(n//2):
        for a in (X, Y):
            ops.append(np.kron(np.kron(z, a), np.eye(2**(n//2-j-1))))
        z = np.kron(z, Z)
    def op(f):
        return sum(a*x for a, x in zip(f, ops))

    rng = np.random.default_rng(321)
    h = sum(1j*(-1)**j*ops[j] @ ops[j+1] for j in range(n-1))
    r = np.array([(-1)**(j*(j-1)//2) for j in range(n)])
    def deriv(f):
        b = np.pad(f*r, 1)
        return 2*r*(b[2:] - b[:-2])

    for _ in range(10):
        f, g = rng.normal(size=(2, n))
        y = op(f) @ op(g)
        test = 1j*(op(deriv(f)) @ op(g) + op(f) @ op(deriv(g)))
        assert np.max(abs(h @ y - y @ h - test)) < 1e-12
    print('10 even packet commutators agree to 1e-12')


if __name__ == '__main__':
    kernel()
    clifford()
