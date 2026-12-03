"""Certify the coefficient of Db^-2 with unrestricted wall motion at n=2,3.

Sparse floating solves propose dyadic vectors. Exact integer residuals,
clock enclosures and strict diagonal dominance certify the final intervals.
"""

import argparse
import json
from math import isqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from wall_transfer import geometry, port_terms, vertex


SCALE = 2**50


def clock_floor(n, a, b, root):
    """Lower enclosure for SCALE times the two clock amplitudes, error < 2."""
    if n == 2:
        if a == 1 and b == 1:
            return SCALE // 2
        if a == 1 or b == 1:
            return root // 4
        return SCALE // 4
    ends = int(a in (0, 3)) + int(b in (0, 3))
    if ends == 2:
        return (5 * SCALE - root - 1) // 20
    if ends == 0:
        return (5 * SCALE + root) // 20
    return root // 10


class ZeroPenaltyBlock:
    def __init__(self, n):
        hops, diagonal, penalty, _, cuts, allowed, walls = geometry(n, None)
        p = penalty == 0
        q = ~p
        self.hops = hops[p][:, p].astype(np.int64)
        self.diag = diagonal[p]
        self.cuts, self.allowed, self.walls = cuts[p], allowed[p], walls[p]
        self.n = n
        root = isqrt((2 if n == 2 else 5) * SCALE**2)
        # 4 cos(pi/(n+2)) is 2 sqrt(2) or 1+sqrt(5), respectively.
        self.offset = 2 * root if n == 2 else SCALE + root
        self.degree = int(np.max(self.hops.getnnz(axis=1)))
        gap_floor = int(np.min(self.diag - self.hops.getnnz(axis=1))) * SCALE + self.offset
        assert gap_floor >= 2 * SCALE
        self.lu = splu((self.hops + diags(self.diag + self.offset / SCALE)).tocsc())

        # Port words start the breadth-first enumeration, in port_terms order.
        nbits = 2 * n + 1
        sq = np.zeros((len(p), nbits), dtype=np.int64)
        for idx, (_, a, b) in enumerate(port_terms(n)):
            assert q[idx] and cuts[idx, 0] == cuts[idx, 1]
            sign = np.where(np.arange(nbits) < cuts[idx, 0], -1, 1)
            sq[idx] = sign * clock_floor(n, a, b, root)
        off_block = hops[p][:, q].astype(np.int64)
        divided = sq[q] // penalty[q, None]
        degree_q = int(np.max(off_block.getnnz(axis=1)))
        assert degree_q * max_abs(divided) < 2**63
        rhs = -off_block @ divided
        # Clock rounding costs <2 units, division rounding at most one more.
        self.payload = [self.solve(rhs[:, bit], 3 * degree_q) for bit in range(nbits)]

    def solve(self, rhs, rhs_radius):
        approx = self.lu.solve(rhs / SCALE)
        assert np.max(abs(approx)) < 2**10
        x = np.rint(approx * SCALE).astype(np.int64)
        # The following first term is exact in int64, the second uses Python
        # integers. The true scalar offset differs from offset/SCALE by <2/SCALE.
        assert (self.degree + max_abs(self.diag)) * max_abs(x) + max_abs(rhs) < 2**63
        integral = self.diag * x + self.hops @ x - rhs
        resid = integral.astype(object) * SCALE + self.offset * x.astype(object)
        rad = (max_abs(resid) + 2 * max_abs(x) + SCALE - 1) // SCALE + rhs_radius
        # The symmetric block is row diagonally dominant with margin >= 2.
        return x, (rad + 1) // 2

    def derivative(self, p, flip, allowed):
        factors = vertex(p, flip, self.cuts, allowed)
        x, err = self.payload[p]
        factor = max_abs(factors)
        assert factor * max_abs(x) < 2**63
        return factors * x, factor * err

    def entry(self, a, b, allowed):
        centre = radius = 0
        for fa, fb in ((a, b), (b, a)):
            ya, err_a = self.derivative(a, fa, allowed)
            yb, err_b = self.derivative(b, fb, allowed)
            z, err_z = self.solve(yb, err_b)
            # Dot products and absolute sums use unbounded integers throughout.
            ya, z = ya.astype(object), z.astype(object)
            centre -= int(ya @ z)
            radius += (err_a * sum(abs(z)) + err_z * sum(abs(ya)) +
                       len(z) * err_a * err_z)
        unit = 10**15
        return [int((centre - radius) * unit // SCALE**2),
                int(-(-(centre + radius) * unit // SCALE**2))]


def max_abs(x):
    return int(np.max(abs(x)))


def certificate(n):
    block = ZeroPenaltyBlock(n)
    out = {}
    for mode, active in (("physical", block.allowed),
                         ("wall_conversion_disabled", block.allowed & ~block.walls)):
        out[mode] = {"internal_last_to_first": block.entry(n, n + 1, active),
                     "aligned_first_to_first": block.entry(1, n + 1, active)}
    return dict(n=n, cutoff=None, coefficient_unit="1e-15", intervals=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=int, choices=(2, 3), nargs="+")
    for size in parser.parse_args().cells:
        print(json.dumps(certificate(size)), flush=True)
