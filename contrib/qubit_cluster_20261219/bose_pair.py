"""Finite-size illustration of the continuum delta convention on a unit circle."""
import numpy as np
from scipy.linalg import cholesky_banded, cho_solve_banded
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigsh
from threshold import h


r = (2+h-np.sqrt(h*(4+h)))/2
b = ((1-r**2)/2)**2 + ((1-r)*(1+r**2)/2)**2 / (1-r**2)


def continuum(g):
    k = brentq(lambda q: q*np.tan(q/2) - b*g/h, 0, np.pi)
    return 2*h*k*k


def lattice(length, g):
    # Oriented separation 2,...,L-2 in total momentum zero.
    # Restriction to even arrays implements exchange symmetry.
    n = length - 3
    u = 4+h+g/length
    A = np.zeros((3, n))
    A[0] = 4*u-4
    A[0, [0, -1]] -= 2
    A[0, [1, -2]] -= 2/3
    A[1, :-1] = -2*u
    A[2, :-2] = 2
    factor = cholesky_banded(A, lower=True)

    def solve(x):
        y = cho_solve_banded((factor, True), (x+x[::-1])/2)
        return (y+y[::-1])/2

    op = LinearOperator((n, n), matvec=solve, dtype=float)
    val, = eigsh(op, k=1, which="LA", v0=np.ones(n),
                 return_eigenvectors=False, tol=1e-11)
    return length**2 / val


if __name__ == "__main__":
    print(f"h={h:.11f}  b={b:.11f}")
    lengths = (64, 256, 1024, 4096, 16384)
    print("g  ", *[f"L={length:<10d}" for length in lengths], "limit")
    for strength in (0.25, 1, 4, 16):
        levels = [lattice(length, strength) for length in lengths]
        target = continuum(strength)
        print(f"{strength:4g}", *[f"{v:12.8f}" for v in levels + [target]])
        assert abs(levels[-1]-target) < 0.005 * target
