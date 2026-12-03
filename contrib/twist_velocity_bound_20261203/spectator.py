"""A gapped spectator makes the Renyi-2 length arbitrarily small at fixed d = 4 (README section 4, item (b)).

Chain: XX (J = 1; c = 1, v = 1) stacked with a transverse-field Ising chain H = -sum (Z Z + g X) at g > 1 (gapped,
correlation length xi = 1/ln g).  Every seam quantity of a stack factorizes, so
   Tr rho_l^2 (stack) = Tr rho_l^2 (XX) * Tr rho_l^2 (Ising)  ->  (eps_XX/l)^(1/4) * P_inf(g),
   eps2 (stack) = eps_XX * P_inf(g)^4,     q (stack) = q_XX + q_Ising,     A = 1.
The Ising factor is computed from the Majorana covariance matrix of a long ring (no recalled closed forms):
   H = (i/4) sum_jk A_jk a_j a_k,   Gamma = -i sign(iA),   Tr rho_block^2 = sqrt(det[(1 - Gamma_block^2)/2]),
   |<psi_1|psi_2>|^2 = sqrt(det[(1 - Gamma_1 Gamma_2)/2]).

The saturated purity is cross-checked against the corner-transfer-matrix product formula for the half-infinite
Ising chain [recalled from Peschel / Its-Jin-Korepin; checked here against the direct computation]:
   P_inf = [ prod_{l>=0} (1 + x^(2(2l+1))) / (1 + x^(2l+1))^2 ]^2,   x = exp(-pi K(k')/K(k)),  k = 1/g,
which is then used alone for correlation lengths beyond the reach of the direct computation.

Usage: python3 spectator.py        (about 25 seconds on 4 threads).  Writes spectator.json.
"""
import os
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "4")
import json
import numpy as np
from scipy.special import ellipk

EPS_XX = 0.0993265830      # Renyi-2 length of the XX chain (xx_twist.py)
Q_XX = 2 / np.pi
DELTA_T_XX = 0.14439       # time-like deficit of the XX chain (xx_twist.py)

def ising_cov(n, g, sign=-1.0):
    """Majorana covariance of the ground state of the Ising ring of n spins in the even-parity sector
    (a_{2j-1} = string * Z_j, a_{2j} = string * Y_j;  X_j = i a_{2j-1} a_{2j},  Z_j Z_{j+1} = i a_{2j} a_{2j+1};
    the closing bond carries the sign -1 in the even sector)."""
    A = np.zeros((2 * n, 2 * n))
    for j in range(n):
        A[2 * j, 2 * j + 1] = -2 * g
        if j < n - 1:
            A[2 * j + 1, 2 * j + 2] = -2.0
    A[2 * n - 1, 0] = -2.0 * sign
    A = A - A.T
    # Gamma = -i sign(iA) = A (A^T A)^(-1/2), evaluated in real arithmetic; E = -(1/4) tr (A^T A)^(1/2)
    w2, U = np.linalg.eigh(A.T @ A)
    w = np.sqrt(np.clip(w2, 1e-300, None))
    G = A @ ((U / w[None, :]) @ U.T)
    G = 0.5 * (G - G.T)
    E = -0.25 * np.sum(w)
    return G, E

def half_logdet(Mat):
    s, ld = np.linalg.slogdet(Mat)
    return 0.5 * ld

def purity(G, l):
    B = G[:2 * l, :2 * l]
    return np.exp(half_logdet((np.eye(2 * l) - B @ B) / 2))

def overlap2(G1, G2):
    return np.exp(half_logdet((np.eye(len(G1)) - G1 @ G2) / 2))

def P_ctm(g):
    k2 = 1.0 / g ** 2
    eps = np.pi * ellipk(1 - k2) / ellipk(k2)          # scipy's ellipk takes the parameter m = k^2
    l = np.arange(0, 4000)
    x = np.exp(-(2 * l + 1) * eps)
    return np.exp(2 * np.sum(np.log1p(x ** 2) - 2 * np.log1p(x)))

out = {}
# ---- validation against the exact diagonalization of universal_ratio_ed.py (critical ring, L = 8)
GL, EL = ising_cov(8, 1.0)
G2, E2 = ising_cov(16, 1.0)
GG = np.zeros((32, 32)); GG[:16, :16] = GL; GG[16:, 16:] = GL
Gbig, Ebig = ising_cov(400, 1.0)
print("validation at g = 1, L = 8:  Tr rho_4^2 = %.6f (ED 0.617701),  p0 = %.6f (ED 0.666472),  L D = %.6f (ED 0.789833);  <ZZ> at L = 400: %.6f (2/pi = %.6f)"
      % (purity(GL, 4), overlap2(G2, GG), 8 * (E2 - 2 * EL), -Ebig / 400 + Gbig[0, 1], 2 / np.pi))
out["validation"] = dict(purity=purity(GL, 4), p0=overlap2(G2, GG), LD=8 * (E2 - 2 * EL), zz=-Ebig / 400 + Gbig[0, 1])

print("\nXX (x) Ising(g):   A = 1, c = 1, v = 1 for every g > 1")
print("   g      xi     P_inf: block purity   p0 = |<0_2L|0_L 0_L>|^2   product formula   q_Ising    q_total   eps2(stack)   kappa = 4 q eps2/(c v)   c v/(4 e q) <= eps_* <= eps_*(XX)")
rows = []
EPS_STAR_XX = EPS_XX * np.exp(4 * DELTA_T_XX)
for g in (3.0, 2.0, 1.5, 1.2, 1.1, 1.05, 1.02):
    xi = 1 / np.log(g)
    n = int(max(200, 40 * xi))
    n += n % 2
    G, E = ising_cov(n, g)
    Pinf = purity(G, n // 2)                      # block of n/2 sites: both ends far apart on the scale xi
    Gh, Eh = ising_cov(n // 2, g)
    GG = np.zeros((2 * n, 2 * n)); GG[:n, :n] = Gh; GG[n:, n:] = Gh
    p0 = overlap2(G, GG)
    zz = -(E / n) + g * G[0, 1]                   # e = -<ZZ> - g <X>,  <X> = i <a_1 a_2> = -Gamma_12
    q = 2 * zz                                    # q = 2 [tr(h s (x) s) - e] = 2 <ZZ>  (the one-site state has <Z> = 0)
    eps2 = EPS_XX * Pinf ** 4
    qtot = Q_XX + q
    kappa = 4 * qtot * eps2
    rows.append(dict(g=g, xi=xi, n=n, Pinf=Pinf, p0=p0, P_ctm=P_ctm(g), q_ising=q, q_total=qtot, eps2=eps2, kappa=kappa,
                     eps_star_lo=1 / (4 * np.e * qtot), eps_star_hi=EPS_STAR_XX))
    print(" %5.2f  %6.2f   %.8f           %.8f                %.8f      %.6f   %.6f   %.4e    %.4e              %.4f, %.4f"
          % (g, xi, Pinf, p0, rows[-1]["P_ctm"], q, qtot, eps2, kappa, 1 / (4 * np.e * qtot), EPS_STAR_XX))
out["table"] = rows

print("\ncloser to criticality, product formula only (q_Ising -> 4/pi, q_total -> 6/pi):")
print("   g - 1      xi          P_inf        eps2(stack)    kappa <=      local slope d ln P_inf / d ln xi  (-> -1/8)")
far = []
prev = None
for dg in (1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
    g = 1 + dg
    P = P_ctm(g); xi = 1 / np.log(g)
    eps2 = EPS_XX * P ** 4
    kap = 4 * (6 / np.pi) * eps2
    sl = np.nan if prev is None else np.log(P / prev[1]) / np.log(xi / prev[0])
    prev = (xi, P)
    far.append(dict(dg=dg, xi=xi, Pinf=P, eps2=eps2, kappa_upper=kap, slope=None if np.isnan(sl) else float(sl)))
    print("  %.0e   %.3e   %.6f    %.4e    %.4e     %s" % (dg, xi, P, eps2, kap, "" if np.isnan(sl) else "%.4f" % sl))
out["near_critical"] = far
json.dump(out, open("spectator.json", "w"), indent=1)
