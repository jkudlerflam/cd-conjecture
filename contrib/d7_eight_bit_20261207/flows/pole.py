"""Bounded-control pole reduction of the original seven-state transfer.

All roots sought here belong to the normalized leading symbol.  The reduced
symbol at delta zero is a limit.  Positive delta returns the whole physical
symbol, conjugated and rescaled by an invertible real congruence.
"""
from pathlib import Path
import sys

import numpy as np
from scipy import linalg

INVERSE = Path(__file__).resolve().parents[2] / "d7_larger_n_20261129/inverse_search"
sys.path.insert(0, str(INVERSE))
from inverse import coefficient_table


class PathPole:
    """Endpoint heat-kernel poles evaluated in the real orthonormal clock."""

    def __init__(self, n):
        self.n = n
        angles = np.pi * np.arange(1, n + 2) / (n + 2)
        self.eigenvalues = 2 * np.cos(angles)
        vectors = np.sqrt(2 / (n + 2)) * np.sin(
            np.outer(np.arange(1, n + 2), angles))
        # Residues of [(pI - A)^(-1)]_0r as [spectral index, position].
        residues = (vectors * vectors[0]).T
        gaps = self.eigenvalues[:, None] - self.eigenvalues[None, :]
        np.fill_diagonal(gaps, np.inf)
        self.slopes = residues**2
        self.constants = 2 * residues * ((1 / gaps) @ residues)

        a = self.slopes[0, :-1]
        b_left = self.constants[0, :0:-1]
        b_right = self.constants[0, :-1]
        self.axes = np.stack((a, b_left, b_right), axis=1)
        self.q, self.r = linalg.qr(self.axes)
        self.r[3:] = 0
        self.threshold = self.eigenvalues[0]

        weights = vectors[:, 0]**2
        p = np.cumsum(weights[::-1])[-2::-1]
        left, right = np.diag(p[1:], 1), np.diag(1 - p[:-1], 1)
        self.basis = np.array([np.eye(n), np.diag(p), left + left.T,
                               right + right.T, 1j*(left-left.T),
                               1j*(right-right.T)])

    def regular(self, delta):
        """All terms outside the simultaneous (0,0) heat-kernel pole."""
        x = self.eigenvalues
        den = 2*delta + (x[0]-x[:, None]) + (x[0]-x[None, :])
        den[0, 0] = np.inf
        inv = 1.0 / den
        a, b = self.slopes, self.constants
        g = (a.T @ (2*inv**3) @ a + b.T @ inv @ b
             + a.T @ (inv**2) @ b + b.T @ (inv**2) @ a)
        return -g[:0:-1, :-1]

    def compressed(self):
        q = self.q[:, 3:]
        return q.T @ self.regular(0) @ q, q.T @ self.basis @ q

    def finite(self, delta):
        """Stable representation at a positive gap and its congruence matrix."""
        if delta <= 0:
            raise ValueError("the finite seven-state member requires delta > 0")
        d = np.ones(self.n)
        d[:3] = [delta**1.5, np.sqrt(delta), np.sqrt(delta)]
        congruence = self.q * d
        projected = d[:, None] * self.r / d[:3][None, :]
        kernel = np.array([[-.25, 0, -.25], [-.25, 0, -.5], [0, 0, 0]])
        t = congruence.T @ self.regular(delta) @ congruence
        t += projected @ kernel @ projected.T
        return t, congruence.T @ self.basis @ congruence, congruence


class FourNodes:
    """Degree-five compressed reciprocal symbol in four real controls."""

    def __init__(self, t, basis):
        self.n = len(t)
        self.scale = linalg.norm(t, 2)
        self.powers, self.tab = coefficient_table(t / self.scale, basis[:4].real)
        self.scales = np.max(abs(self.tab), axis=1)
        cols = {tuple(p): i for i, p in enumerate(self.powers)}
        self.zero_col = cols[(0, 0, 0, 0)]
        self.lead = self.tab[-1, self.zero_col]
        self.dtab = np.zeros((self.n, 4, len(cols)))
        unit = np.eye(4, dtype=int)
        for j, p in enumerate(self.powers):
            for a in np.flatnonzero(p):
                self.dtab[:, a, cols[tuple(p-unit[a])]] += p[a]*self.tab[:self.n, j]
        self.starts = np.arange(4)

    def monomials(self, x):
        powers = np.ones((4, self.n+1))
        powers[:, 1:] = np.cumprod(np.broadcast_to(x[:, None], (4, self.n)), axis=1)
        return np.prod(powers[self.starts, self.powers], axis=1)


def physical_values(n, controls):
    mu, eta, lr, rr, li, ri = controls
    return dict(n=n, mu=str(mu), eta=str(eta), kappaL=[str(lr), str(li)],
                kappaR=[str(rr), str(ri)])
