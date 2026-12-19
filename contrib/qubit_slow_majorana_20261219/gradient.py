"""Test the staggered signs of the odd cubic and its one-particle contraction."""
import numpy as np


def check():
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    n = 14
    x = []
    w = np.eye(1)
    for j in range(n//2):
        for a in (X, Y):
            x.append(np.kron(np.kron(w, a), np.eye(2**(n//2-j-1))))
        w = np.kron(w, Z)
    r = [(-1)**(j*(j-1)//2) for j in range(n)]
    u = [r[j]*a for j, a in enumerate(x)]
    B = [1j*x[j]@x[j+1] for j in range(n-1)]
    for j in (5, 6, 7, 8):
        for l in range(2, 6):
            A = B[j-l] + B[j+l-1]
            v = 1j*u[j] @ (u[j-l] @ u[j-l+1] - u[j+l-1] @ u[j+l])
            err = r[j-1]*(x[j]@A + A@x[j]) - 2*(-1)**(l-1)*v
            assert np.max(abs(err)) == 0
    print('16 cubic sign tests exact')
    # Signed displacement covariance in either half-circle vacuum.
    for sign in (-1, 1):
        def C(a):
            return 0 if a % 2 == 0 else 2j*sign/(np.pi*a)
        for l in range(2, 60):
            for k in (0., .713, np.pi):
                def phase(a):
                    return np.exp(1j*k*a)
                def wick(a, b):
                    return 1j*(C(a)*phase(b)-C(b)*phase(a)+C(b-a))
                linear = wick(-l, 1-l)-wick(l-1, l)
                want = -2*(C(l)*np.sin(k*(l-1))-C(l-1)*np.sin(k*l))
                assert abs(linear-want) < 1e-13
                if k != .713:
                    assert abs(linear) < 1e-13
    print('Wick symbol at 0, .713, pi checked through distance 59')


if __name__ == '__main__':
    check()
