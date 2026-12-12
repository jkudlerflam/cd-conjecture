"""Independent free-ring checks and an n=2 carrier calculation. No input files."""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from itertools import combinations, combinations_with_replacement, product
import math

import mpmath as mp
import numpy as np


def carrier_margins(precision):
    """Compute the determinant quartic, without using any saved root angles."""
    with mp.workdps(precision):
        n, p, size = 2, 3, 6
        q, w, D = mp.mpf(1) / 16, mp.mpf(1) / 2, mp.mpf(10000)
        eps = eta = mp.mpf("1e-6")
        clock = mp.matrix([[-1, -q, 0], [-q, 0, -q], [0, -q, 0]])
        levels, vec = mp.eigsy(clock)
        a = 3 - levels[0]
        field = mp.diag([eps * sum(vec[j, 0] ** 2 for j in range(i + 1, p)) / q ** 2
                         for i in range(n)])
        h = mp.diag([a] * p + [a + D] * p)
        for i in range(n):
            h[i, i + 1] = h[i + 1, i] = -w
            h[p + i, p + i + 1] = h[p + i + 1, p + i] = -1
        h[0, p] = h[p, 0] = -1
        h[size - 1, n] = -mp.j * eta / D ** n
        h[n, size - 1] = mp.conj(h[size - 1, n])
        pair = mp.matrix(size ** 2)
        for i, j, l in product(range(size), repeat=3):
            pair[size * i + l, size * j + l] += h[i, j]
            pair[size * l + i, size * l + j] += h[i, j]
        inv = pair ** -1
        left, right = mp.matrix(size ** 2, n), mp.matrix(size ** 2, n)
        for r in range(size ** 2):
            i, j = divmod(r, size)
            if i < n:
                left[r, i] = inv[r, size * (size - 1)]
            if j < n:
                right[r, j] = inv[r, size * (size - 1)]
        cross = left.H * inv * right
        onsite = left.H * inv * left + right.H * inv * right
        scale = D ** (2 * p)
        hop = cross.apply(lambda x: -2 * scale * mp.re(x))
        diag = onsite.apply(lambda x: -2 * mp.j * scale * mp.im(x)) + field
        coeffs = [mp.mpc(0) for _ in range(5)]
        for i, xi in enumerate((hop, diag, hop.T)):
            for j, xj in enumerate((hop, diag, hop.T)):
                coeffs[i + j] += xi[0, 0] * xj[1, 1] - xi[0, 1] * xj[1, 0]
        zs = mp.polyroots(coeffs, maxsteps=500, extraprec=100)
        assert max(abs(abs(z) - 1) for z in zs) < mp.mpf("1e-42")
        ks = sorted(mp.arg(z) for z in zs)
        assert abs(sum(ks)) < mp.mpf("1e-42")

        def margin(points):
            return min(abs(mp.arg(mp.exp(mp.j * (a - b))))
                       for a, b in combinations(points, 2))

        ds = margin(ks), margin([a + b for a, b in combinations_with_replacement(ks, 2)])
        slopes = []
        for k in ks:
            z = mp.exp(mp.j * k)
            eig, basis = mp.eighe(hop * z + hop.T / z + diag)
            index = min(range(n), key=lambda j: abs(eig[j]))
            assert abs(eig[index]) < mp.mpf("1e-42")
            v = basis[:, index]
            slope = mp.re((v.H * (mp.j * (hop * z - hop.T / z)) * v)[0, 0])
            assert k * slope > 0
            slopes.append(abs(slope))
        return (*ds, min(slopes))


def parity_parts(values):
    """Unprojected product and signed product, accumulated as even and odd sums."""
    even, odd = 1.0, 0.0
    for factor in values:
        even, odd = even + odd * factor, odd + even * factor
    return even, odd


def test_free_ring(bands, M, t=0.41):
    """Exact occupation products vs the theta sum and oscillator partitions.

    Dispersion of each band is 2A(cos(kF) - cos(k-theta)).
    The energies and log traces use the continuum bulk integral.
    """
    pi = math.pi
    edges = [(sign * (theta + sign * kF) * M / (2 * pi), 2 * A * math.sin(kF))
             for A, theta, kF in bands for sign in (-1, 1)]
    bulk = sum(2 * A / pi * (kF * math.cos(kF) - math.sin(kF))
               for A, _, kF in bands)
    casimir = -sum(v for _, v in edges) / 24
    exact, predicted, Z, theta_sum = [], [], 0.0, 0.0
    for parity in (0, 1):
        alpha = (1 - parity) / 2
        mesh = (np.arange(M) + alpha) * (2 * pi / M)
        e = np.concatenate([2 * A * (math.cos(kF) - np.cos(mesh - theta))
                            for A, theta, kF in bands])
        filled = e < 0
        change = parity ^ (int(filled.sum()) % 2)
        center = math.fsum(e[filled]) - M * bulk
        exact.append((center + change * min(abs(e))) * M / (2 * pi))
        Z += math.exp(-M * t * center) * parity_parts(np.exp(-M * t * abs(e)))[change]
        # Dynamic program for zero modes, enforcing parity of sum(z).
        best, weight = [0.0, math.inf], [1.0, 0.0]
        shift = parity / 2
        for y, v in edges:
            mid = round(y - shift)
            new_best, new_weight = [math.inf, math.inf], [0.0, 0.0]
            for m in range(mid - 16, mid + 17):
                cost = v * (m + shift - y) ** 2 / 2
                for j in (0, 1):
                    idx = (m + j) % 2
                    new_best[idx] = min(new_best[idx], cost + best[j])
                    new_weight[idx] += math.exp(-2 * pi * t * cost) * weight[j]
            best, weight = new_best, new_weight
        target = (parity - int(shift * len(edges))) % 2
        predicted.append(casimir + best[target])
        theta_sum += weight[target]
    bosons = theta_sum * math.exp(-2 * pi * t * casimir)
    for _, v in edges:
        for m in range(1, 100):
            bosons /= 1 - math.exp(-2 * pi * t * v * m)
    return min(exact), min(predicted), abs(Z / bosons - 1)


def main():
    a, b = carrier_margins(70), carrier_margins(95)
    with mp.workdps(60):
        assert max(abs(x / y - 1) for x, y in zip(a, b)) < mp.mpf("1e-38")
    print("n=2 carrier, delta2, delta4, minimum absolute eigenvalue slope")
    print(" ".join(mp.nstr(x, 14) for x in b))
    assert 0.0053 < b[0] < 0.0054 and 2.97e-7 < b[1] < 2.99e-7
    # Independent free symbol from the example in section 10.
    for M, target in [(1200, -1 / 12), (1201, -1 / 18)]:
        x, y, dz = test_free_ring([(1.0, 0.0, math.pi / 3)], M)
        print("one band, M, scaled energy / v, prediction / v, relative trace error",
              M, x / math.sqrt(3), y / math.sqrt(3), dz)
        assert abs(y / math.sqrt(3) - target) < 1e-12
        assert abs(x - y) < 3e-4 and dz < 1e-3
    # Two off-center bands, with a common spin projection, not two independent seams.
    for M in (128, 257, 512, 1025):
        x, y, dz = test_free_ring([(1.3, -0.23, 1.19), (0.65, 0.09, 1.73)], M)
        print("two bands, M, scaled energy, prediction, relative trace error", M, x, y, dz)
        assert abs(x - y) < 1 / M and dz < 4 / M


if __name__ == "__main__":
    main()

