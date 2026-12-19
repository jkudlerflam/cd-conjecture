"""Compare limiting slow formulas with a finite Clifford representation."""
import numpy as np
from scipy.integrate import quad

pi = np.pi
A = 0.731


def slow_matrices(n):
    assert n % 4 == 0
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    ops, b = [], []
    z = np.eye(1)
    for j in range(n//2):
        for a in (X, Y):
            ops.append(np.kron(np.kron(z, a), np.eye(2**(n//2-j-1))))
        z = np.kron(z, Z)
    for j in range(n):
        b.append((1j if j < n-1 else -1j)*ops[j] @ ops[(j+1) % n])
    return b


def autocorr(b, t, z, sigma):
    E, V = np.linalg.eigh(sum((t-sigma*z*(-1)**j)*op for j, op in enumerate(b)))
    assert E[1] > E[0]+1e-8
    probs = abs(V.conj().T @ (b[0] @ V[:, 0]))**2
    return probs @ np.exp(-1j*A*(E-E[0]))


def cancel(n):
    k = np.arange(1, n, 2)*pi/n
    def q(l, a):
        return np.mean(np.exp(1j*(l*k-4*(4/pi**2)*a*np.sin(k))))
    return abs(q(1, 0))**2+q(0, A)**2-q(-1, A)*q(1, A)


if __name__ == '__main__':
    for N in (4, 8, 12, 16):
        bonds = slow_matrices(N)
        for t, z in [(0, 4/pi**2), (1/pi, 1/pi), (-1/pi, 1/pi)]:
            val = sum(autocorr(bonds, t, z, s) for s in (1, -1))/2
            exact = cancel(N) if not t else (1+np.exp(-8j*A/pi))/2
            assert abs(val-exact) < 1e-12
        print(N, "cancellation and both dimer signs agree to 1e-12")
    # Check the slow susceptibility contraction at q=pi, u large.
    for u in (1, 10, 100, 1000):
        val = 4/pi*quad(lambda x: (1+np.cos(2*x))*np.exp(-8*u*np.sin(x)),
                         0, pi/2, points=[2**k/(8*u) for k in range(7) if 2**k/(8*u)<pi/2],
                         epsabs=1e-14)[0]
        print("u", u, "pi*u times contraction %.10f" % (pi*u*val))
    assert abs(pi*u*val-1) < 1e-7
