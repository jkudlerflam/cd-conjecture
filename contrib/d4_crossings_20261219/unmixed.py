"""Tests for one-site changes after allowing transverse fields from swaps."""
import numpy as np

from cancel import arb, balls, ctx, equations, search, verify


def omit(E, include):
    # Project out any boundary-label coefficient times this one data Pauli.
    A = balls(np.array([include(t.reshape(2, 2)).ravel() for t in np.eye(4)]).T)
    return E-A@(A.T@E)/4


def relaxed(d):
    E = equations(d, False)
    I = np.eye(2)
    Z = np.diag([1, -1])
    K = np.kron
    E[64:128] = omit(E[64:128], lambda U: K(K(I, Z), U))
    E[128:] = omit(E[128:], lambda U: K(U, K(I[::-1], I)))
    return E


if __name__ == "__main__":
    ctx.prec = 120
    E = relaxed(arb(1))
    verify(E, *search(E))
