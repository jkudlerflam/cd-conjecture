"""Species analysis of a U(1) d=4 bond (q = occupation 0..3).

species(h, L, NMAX): lowest n-body dispersion E_n(K) on a ring (n = 1..NMAX, all K), continuum threshold
C_n(K) = min_{m,k} E_m(k) + E_{n-m}(K-k) built from the same ring data, and for each n:
  K_n (argmin), e_n = E_n(K_n)/n, bound_n = E_n(K_n) < C_n(K_n) - delta, curvature (inverse mass) at K_n,
  resonant_n = K_n == K_m + K_{n-m} mod 2pi for a decomposition into species with the same e (degenerate split).
Family `inchworm(p)`: 6 single-transfer amplitudes (reflection-symmetric pairs), U2, U3, 6 NN Vab, 2 pair hops.
"""
import numpy as np
from fb import bond, basis

PAIRS = [(1, 0), (2, 0), (3, 0), (2, 1), (3, 1), (3, 2)]
MIRROR = {(1, 0): (1, 0), (2, 0): (1, 1), (3, 0): (1, 2), (2, 1): (2, 1), (3, 1): (2, 2), (3, 2): (3, 2)}
NPAR = 6 + 2 + 6 + 2


def inchworm(p):
    p = np.asarray(p, float)
    hops = {}
    for x, (a, b) in zip(p[:6], PAIRS):
        hops[(a, b)] = x
        hops[MIRROR[(a, b)]] = x
    U2, U3 = p[6], p[7]
    V = np.zeros((4, 4))
    iu = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for x, (a, b) in zip(p[8:14], iu):
        V[a, b] = V[b, a] = x
    ph = {(2, 0): p[14], (2, 1): p[15], (3, 0): p[15], (3, 1): 0.0}
    # pair transfers: (2,0)->(0,2) self-mirror; (2,1)->(0,3) mirror (3,0)->(1,2)
    return bond(hops=hops, U2=U2, U3=U3, Vab=V, pairhops=ph)


def species(h, L=12, NMAX=6, delta=0.02):
    E = np.zeros((NMAX + 1, L))
    for n in range(1, NMAX + 1):
        B = basis(L, n)
        E[n] = [B.levels(h, k, 1)[0] for k in range(L)]
    out = []
    C = np.full((NMAX + 1, L), np.inf)
    for n in range(2, NMAX + 1):
        for m in range(1, n // 2 + 1):
            for K in range(L):
                C[n, K] = min(C[n, K], np.min(E[m] + np.roll(E[n - m][::-1], K + 1)))  # E_m(k)+E_{n-m}(K-k)
    for n in range(1, NMAX + 1):
        K = int(np.argmin(E[n]))
        curv = (E[n][(K + 1) % L] + E[n][K - 1] - 2 * E[n][K]) / (2 * np.pi / L) ** 2
        bound = n == 1 or E[n][K] < C[n][K] - delta
        out.append(dict(n=n, K=K, e=E[n][K] / n, bound=bool(bound), curv=curv,
                        gap=(C[n][K] - E[n][K]) if n > 1 else np.inf))
    return out, E, C


def check_roll():
    # E_m(k) + E_{n-m}(K-k): index (K-k) mod L. np.roll(x[::-1], K+1)[k] = x[(K-k) mod L]
    L = 7; x = np.arange(L); K = 3
    y = np.roll(x[::-1], K + 1)
    assert all(y[k] == x[(K - k) % L] for k in range(L))


check_roll()
