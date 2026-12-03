"""Free-fermion form of the replica twist (README section 5, eqs. (32), (33)): the swap seam is a pair of copy fluxes.

Checks, all exact at finite L:
 (a) single-particle spectrum of a 2L fermion ring with boundary sign eta' = union of two L rings with boundary phases
     +sqrt(eta'), -sqrt(eta')   (random two-band number-conserving chain with complex hopping);
 (b) XX spin ring (Jordan-Wigner): D(L) = E_L(phi_0 + pi/2) + E_L(phi_0 - pi/2) - 2 E_L(phi_0) = 2|E_L| (1 - cos(pi/2L));
 (c) fermion ring with periodic boundary condition at all lengths: D = E_L(pi) - E_L(0), twice the vacuum value;
 (d) the uniformly spread copy rotation: D(L) <= (pi^2/(4L)) |<hopping energy per bond>| (C126), an equality up to O(L^-3) for XX;
 (e) D(L) L -> (pi^2/4) D_w with D_w = (1/2pi) sum_F |v_F| the Drude weight, i.e. pi A/4 with A = (1/2) sum_F |v_F|.

Usage: python3 free_flux.py      (a few seconds)
"""
import os
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "2")
import json
import numpy as np
rng = np.random.default_rng(7)
out = {}

def ring_matrix(A0, B, n, phase):
    """n-cell ring, m orbitals per cell: on-site A0 (Hermitian), hopping B from cell x+1 to x; closing bond times `phase`."""
    m = A0.shape[0]
    H = np.zeros((n * m, n * m), dtype=complex)
    for x in range(n):
        H[x * m:(x + 1) * m, x * m:(x + 1) * m] = A0
        y = (x + 1) % n
        ph = phase if x == n - 1 else 1.0
        H[x * m:(x + 1) * m, y * m:(y + 1) * m] += ph * B
        H[y * m:(y + 1) * m, x * m:(x + 1) * m] += np.conj(ph) * B.conj().T
    return H

# (a) two-band random chain
m = 2
A0 = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)); A0 = (A0 + A0.conj().T) / 2
B = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
worst = 0.0
for L in (5, 8, 13):
    for etap in (1.0, -1.0):
        s2 = np.sort(np.linalg.eigvalsh(ring_matrix(A0, B, 2 * L, etap)))
        r = np.sqrt(complex(etap))
        su = np.sort(np.concatenate([np.linalg.eigvalsh(ring_matrix(A0, B, L, r)), np.linalg.eigvalsh(ring_matrix(A0, B, L, -r))]))
        worst = max(worst, np.abs(s2 - su).max())
print("(a) two-band random chain: max |spec(2L ring, eta') - spec(L ring, +sqrt eta') U spec(L ring, -sqrt eta')| = %.1e" % worst)
out["a_spec_err"] = worst

# (b)-(e) XX
def EF(L, N, phi, J=1.0):
    """N-fermion ground energy of the XX band on an L ring with flux phi (closing bond phase e^{i phi})."""
    e = np.linalg.eigvalsh(ring_matrix(np.zeros((1, 1)), 0.5 * J * np.ones((1, 1)), L, np.exp(1j * phi)))
    return e[:N].sum()

print("(b,d) XX spin ring:   L   D(L) from ring energies   flux-pair formula   2|E_L|(1-cos(pi/2L))   spread bound pi^2|e_L|/(4L)   L D")
rows = []
for L in (4, 6, 8, 10, 32, 34, 256):
    N = L // 2
    phi0 = np.pi if N % 2 == 0 else 0.0                 # Jordan-Wigner flux of the L ring; the 2L ring always has flux pi (N' = L even)
    EL = EF(L, N, phi0); E2 = EF(2 * L, L, np.pi)
    D = E2 - 2 * EL
    Dflux = EF(L, N, phi0 + np.pi / 2) + EF(L, N, phi0 - np.pi / 2) - 2 * EL
    closed = 2 * abs(EL) * (1 - np.cos(np.pi / (2 * L)))
    spread = np.pi ** 2 * abs(EL / L) / (4 * L)
    rows.append(dict(L=L, D=D, D_flux=Dflux, closed=closed, spread_bound=spread))
    print("   %4d   %.10f   %.10f   %.10f   %.10f   %.6f" % (L, D, Dflux, closed, spread, L * D))
out["b_table"] = rows
print("(c) fermion ring with periodic boundary condition at every length (closed shell L = 4m+2):   L   L[E_2L - 2E_L]   L[E_L(pi) - E_L(0)]   (pi v/2 = %.6f, twice pi A/4)" % (np.pi / 2))
rows = []
for L in (6, 10, 34, 258):
    N = L // 2
    Dp = EF(2 * L, L, 0.0) - 2 * EF(L, N, 0.0)
    Df = EF(L, N, np.pi) - EF(L, N, 0.0)
    rows.append(dict(L=L, LD_periodic=L * Dp, LD_flux=L * Df))
    print("   %4d   %.8f   %.8f" % (L, L * Dp, L * Df))
out["c_table"] = rows
print("(e) XX: Drude weight D_w = (1/2pi) sum_F |v_F| = 1/pi ;  (pi^2/4) D_w = pi/4 = %.6f = pi A/4 with A = 1" % (np.pi / 4))
json.dump(out, open("free_flux.json", "w"), indent=1, default=float)
