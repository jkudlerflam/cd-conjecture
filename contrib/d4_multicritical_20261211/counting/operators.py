"""Symmetry-allowed relevant/marginal operators at an N-band free-fermion (Gaussian) fixed point.

2N Fermi points p, each with fields psi_p (momentum -K_p, charge -1) and psi_p^+ (+K_p, +1), scaling
dimension 1/2. We count, as real dimensions, the Hermitian combinations of normal-ordered monomials
of scaling dimension 1 (two fields) and 2 (four distinct fields, or X dX modulo total derivatives)
whose lattice momentum is 0 mod 2pi and, if U(1) is imposed, whose charge is 0.
Momenta: inversion-symmetric bands K_{aR} = k_a, K_{aL} = -k_a, or generic (no inversion)
K_{aR}, K_{aL} independent; k's random (nonresonant), or with one pair-sum resonance k_1 + k_2 = k_3 + k_4.
Not counted: spin/Lorentz restrictions (none are imposed: the lattice has no Lorentz symmetry).
Runtime: ~5 s.
"""
import itertools
import numpy as np
rng = np.random.default_rng(2)


def gens(N, inversion, resonant):
    k = rng.uniform(0.1, np.pi - 0.1, size=2 * N) * np.sqrt(2) % np.pi
    if resonant and N >= 4:
        k[3] = k[0] + k[1] - k[2]        # pair-sum resonance k1 + k2 = k3 + k4
    K = []
    for a in range(N):
        K += [k[a], -k[a]] if inversion else [k[a], -k[N + a]]
    G = []
    for p, Kp in enumerate(K):
        G.append((-Kp, -1, p, 'psi'))
        G.append((+Kp, +1, p, 'psid'))
    return G


def zero_mom(x):
    y = (x / (2 * np.pi)) % 1.0
    return min(y, 1 - y) < 1e-9


def count(N, u1, inversion, resonant=False):
    G = gens(N, inversion, resonant)
    ok = lambda S: zero_mom(sum(g[0] for g in S)) and (not u1 or sum(g[1] for g in S) == 0)
    d1 = sum(ok(S) for S in itertools.combinations(G, 2))
    d2_four = sum(ok(S) for S in itertools.combinations(G, 4))
    d2_der = sum(ok(S) for S in itertools.combinations_with_replacement(G, 2))   # X dY mod total derivatives
    return d1, d2_four + d2_der


if __name__ == "__main__":
    print("columns: N, [dim-1 count, dim-2 count] for (U1,inv) (U1,no-inv) (noU1,inv) (noU1,no-inv)")
    for N in range(1, 7):
        row = [count(N, u, i) for u, i in [(True, True), (True, False), (False, True), (False, False)]]
        row = [tuple(int(x) for x in r) for r in row]
        print(N, row, "| formulas: U1 dim1 = 2N =", 2 * N, "; U1 no-inv dim2 = N(2N-1)+2N =",
              N * (2 * N - 1) + 2 * N, "; U1 inv dim2 = 3N^2 =", 3 * N * N)
    print("one pair-sum resonance k1+k2 = k3+k4 (U1, no inversion), N=4..6:",
          [tuple(int(x) for x in count(N, True, False, True)) for N in (4, 5, 6)])
