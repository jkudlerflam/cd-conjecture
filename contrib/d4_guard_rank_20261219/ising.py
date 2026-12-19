"""Field values from exact walker inverses and critical periodic spin sectors."""
import itertools
import math
import numpy as np
import sympy as sp

from pair_rank import graph, adj


def gains(X):
    m = sp.Rational(4*X+1, 8*X)

    def D(i, j):
        vertices = graph(1, [1]*i, [1]*j)
        k = vertices.index((0, 2))
        return (2*m*sp.eye(len(vertices))-adj(vertices)/4).inv(method="DM")[k, k]

    a, b, c = D(0, 0), D(0, 1), D(1, 1)
    assert b == D(1, 0)
    h, J = (c-a)/16, (c+a-2*b)/64
    assert J > 0
    for bits in itertools.product((0, 1), repeat=4):
        zz = [2*r-1 for r in bits]
        A = sum(h*r-[a, b, c][r+bits[i-1]]/16 for i, r in enumerate(bits))
        B = sum(-a/16+J-J*r*zz[i-1] for i, r in enumerate(zz))
        assert A == B
    print("X", X, "h", float(h), "J", float(J), "critical velocity", float(2*J))


def ring(L):
    # Rotate so the conserved spin product is diagonal.
    worst = 0
    for parity in (0, 1):
        states = [z for z in range(1 << L) if bin(z).count('1') % 2 == parity]
        index = {z: i for i, z in enumerate(states)}
        H = np.zeros((len(states),)*2)
        for i, z in enumerate(states):
            H[i, i] = 2*bin(z).count('1')-L
            for k in range(L):
                w = z ^ (1 << k) ^ (1 << ((k+1) % L))
                H[index[w], i] -= 1
        e = [4*math.sin(math.pi*(j+0.5*(1-parity))/L) for j in range(L)]
        theory = sorted(sum(e[j] for j in range(L) if z & (1 << j))-sum(e)/2
                        for z in states)
        worst = max(worst, max(abs(np.linalg.eigvalsh(H)-theory)))
    return worst


if __name__ == "__main__":
    for X in (9, 16):
        gains(X)
    errors = [ring(L) for L in range(3, 11)]
    assert max(errors) < 1e-11
    print("L=3..10 both parities, largest error", max(errors))
