"""The resolution lengths are unbounded at d = 2, c = 1: the XX chain in a field (README section 4, item (c)).

XX ring with Fermi momentum k_F (magnetization fixed by a field along z, which commutes with H and drops out of every
seam quantity):   v = J sin k_F,   q_inf = (2J/pi) sin k_F,   A = v,   M = J/2 for a field below saturation.
Jin-Korepin at general filling: S_2(l) = (1/4) ln(2 l sin k_F) + Upsilon_2, so the Renyi-2 length is
        eps2(k_F) = eps2(pi/2) / sin k_F,
which diverges at low density, while A/M = 2 sin k_F tends to zero.  Checked here:
 (a) eps2(k_F) sin k_F from the purities of the infinite chain (average over one period of the 2 k_F oscillation);
 (b) the time-like deficit delta_t and eps_* = eps2 exp(4 delta_t) from the cooled seam on a ring of L = 2048 sites,
     and the two sides of the main inequality  c v <= 4 e q eps_*.

Usage: python3 dilute_xx.py        (about 3 minutes on 6 threads).  Writes dilute_xx.json.
"""
import os
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "6")
import json
import numpy as np
from xx_core import hop_matrix, ring_ground, logpurity_from_corr

EPS0 = 0.0993265830          # eps2 at half filling (xx_twist.py)

def corr(l, kF):
    i = np.arange(l)
    d = i[:, None] - i[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        C = np.sin(kF * d) / (np.pi * d)
    C[d == 0] = kF / np.pi
    return C

def Phi(L, N, taus):
    """-ln <Omega| exp(-tau (H_2L - 2 E_L)) |Omega> for the ring of L sites with N fermions (J = 1)."""
    UL, EL, _, _, _ = ring_ground(L, N)
    W = np.zeros((2 * L, 2 * N)); W[:L, :N] = UL; W[L:, N:] = UL
    e, V = np.linalg.eigh(hop_matrix(2 * L, -1.0))
    X = V.T @ W
    res = []; logn = 0.0; t_prev = 0.0
    for t in taus:
        dt = t - t_prev
        nsub = max(1, int(np.ceil(dt * (e[-1] - e[0]) / 2 / 20.0)))
        for _ in range(nsub):
            X = np.exp(-(dt / nsub) * (e - e[0]) / 2)[:, None] * X
            X, R = np.linalg.qr(X)
            logn += np.sum(np.log(np.abs(np.diag(R))))
        t_prev = t
        res.append(-(2 * logn - t * (e[0] * 2 * N - 2 * EL)))
    return np.array(res), EL

out = []
L = 2048
print("  k_F/pi   v = sin k_F   eps2 sin k_F (direct; formula %.6f)   eps2      q_inf     kappa = 4 q eps2/v   delta_t   eps_*     c v      4 e q eps_*   A/M" % EPS0)
for frac in (2, 4, 8, 16):
    kF = np.pi / frac
    v = np.sin(kF); q = 2 * np.sin(kF) / np.pi
    # (a) spatial: average of l (Tr rho_l^2)^4 over one period of the oscillation, at l around 2048
    period = frac                                   # cos(2 k_F l) has period pi/k_F = frac sites
    vals = [l * np.exp(4 * logpurity_from_corr(corr(l, kF))) for l in range(2048, 2048 + period)]
    eps2 = float(np.mean(vals))
    # (b) time-like: Phi on the ring, deficit against (1/4) ln[(L/(pi eps2)) sinh(pi v tau/L)]
    N = L // (2 * frac) * 2                         # even N, so each ring is antiperiodic like the doubled one's halves
    kF_ring = np.pi * N / L
    taus = np.exp(np.linspace(np.log(0.05), np.log(0.15 * L / v), 70))
    P, EL = Phi(L, N, taus)
    eps2f = EPS0 / np.sin(kF_ring)
    cft = 0.25 * np.log((L / (np.pi * eps2f)) * np.sinh(np.pi * np.sin(kF_ring) * taus / L))
    i = int(np.argmax(cft - P))
    dt = float(cft[i] - P[i])
    eps_star = eps2f * np.exp(4 * dt)
    row = dict(kF_over_pi=1 / frac, v=v, eps2_direct=eps2, eps2_times_sin=eps2 * np.sin(kF), q=q, kappa=4 * q * eps2f / v,
               delta_t=dt, tau_at_delta_t=float(taus[i]), eps_star=eps_star, cv=v, bound=4 * np.e * q * eps_star, A_over_M=2 * v,
               tail=float(cft[-1] - P[-1]))
    out.append(row)
    print("  1/%-3d    %.6f      %.6f                              %.5f   %.5f   %.4f               %.4f    %.4f   %.4f   %.4f        %.4f   (Phi - CFT at the largest tau: %+.4f)"
          % (frac, v, row["eps2_times_sin"], eps2f, q, row["kappa"], dt, eps_star, v, row["bound"], 2 * v, -row["tail"]))
json.dump(out, open("dilute_xx.json", "w"), indent=1)
