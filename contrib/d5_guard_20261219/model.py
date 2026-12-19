"""Five-state bond and rational wall selector. Letters 0, 1, W, B, X."""

from fractions import Fraction as Q

import numpy as np

W, B, X = 2, 3, 4
AUX = (B, X)
PAYLOAD = (0, 1)
D = 5


def endpoint(length):
    """Endpoint inverse for mu=5, unsigned hopping 2 and both end loads 4."""
    assert length >= 1
    x = Q(1, 9)
    for _ in range(1, length):
        x = 1 / (5 - 4 * x)
    return x / (1 + 4 * x)


def selector(n):
    """Returns slope and signed chemical shift for n payload bits per gap."""
    assert n >= 1
    size = n + 2
    slope = 2 * (endpoint(size + 1) - endpoint(size - 1))
    nu = 4 * endpoint(size) - 1 - (n + 6) * slope
    return slope, nu


def terms(n, t):
    """Return the physical diagonal penalty, unit virtual map, and bare terms."""
    nu = float(selector(n)[1])
    q = t * t
    penalty, virtual, bare = (np.zeros((D, D, D, D)) for _ in range(3))

    def link(op, dst, src, coeff):
        op[dst + src] += coeff
        op[src + dst] += coeff

    costs = [0, 0, 5 + nu * q**2 / 2, 512, 512]
    for i in range(D):
        for j in range(D):
            bare[i, j, i, j] = (costs[i] + costs[j]) / 2
            if i in AUX and j in AUX:
                penalty[i, j, i, j] = t**-10
            if (i == W and j in AUX) or (i in AUX and j == W):
                penalty[i, j, i, j] = t**-20

    for bit, x, y, pair in [(0, 2, 1, (B, B)), (1, 1, -2, (B, X))]:
        link(virtual, pair, (W, bit), x)
        link(virtual, pair, (bit, W), y)
        bare[W, bit, W, bit] += x**2
        bare[bit, W, bit, W] += y**2
    link(virtual, (B, B), (0, 0), q)
    link(virtual, (X, B), (1, 0), t)
    link(virtual, (X, X), (W, W), 12**0.5)
    bare[0, 0, 0, 0] += q**2
    bare[1, 0, 1, 0] += q
    link(bare, (W, 0), (0, 0), 2 * q)
    link(bare, (0, W), (0, 0), q)
    link(bare, (0, W), (W, W), -q)
    return tuple(op.reshape(D * D, D * D) for op in (penalty, virtual, bare))


def bond(n, t):
    """One-site translation-invariant Hermitian nearest-neighbour interaction."""
    penalty, virtual, bare = terms(n, t)
    return penalty + t**-5 * virtual + bare
