"""Exact free-fermion tests of the twist dictionary on the XX ring (README sections 2, 3 and 6).

Usage: python3 xx_twist.py            (about 3.5 minutes on 6 threads)
Writes xx_twist.json and prints tables.  Units: J = 1, so v = 1, M = 1/2, c = 1.
"""
import os
for v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "6")
import json
from itertools import combinations
import numpy as np
from scipy import integrate, linalg
from xx_core import *

out = {}

# ---------------------------------------------------------------- 1. Renyi-2 length of the infinite chain
def upsilon(n):
    """Jin-Korepin constant [recalled, checked below]: S_n(l) = (1/6)(1+1/n) ln(2 l) + Upsilon_n, half-filled XX chain."""
    def f(t):
        a = (n / (n - 1.0)) * (1.0 / (n * np.sinh(t / n)) - 1.0 / np.sinh(t)) / np.sinh(t)
        b = (1 + 1.0 / n) / 6.0 * np.exp(-2 * t)
        return (a - b) / t
    val = integrate.quad(f, 1e-8, 1.0, limit=200)[0] + integrate.quad(f, 1.0, 80.0, limit=200)[0]
    return val

U2 = upsilon(2.0)
eps2 = 0.5 * np.exp(-4 * U2)
print("Jin-Korepin Upsilon_2 = %.10f  ->  eps_2 = exp(-4 Upsilon_2)/2 = %.10f sites" % (U2, eps2))
rows = []
for l in (64, 65, 256, 257, 1024, 1025):
    lp = logpurity_from_corr(infinite_corr(l))
    rows.append((l, l * np.exp(4 * lp)))
print("direct: l * (Tr rho_l^2)^4 on the infinite chain (-> eps_2, with (-1)^l/l corrections)")
for l, e in rows:
    print("   l=%5d   %.8f" % (l, e))
eps2_num = 0.5 * (rows[-1][1] + rows[-2][1])
print("   even/odd average at l=1024,1025: %.8f   (formula %.8f)" % (eps2_num, eps2))
out["Upsilon_2"] = U2; out["eps2_JK"] = eps2; out["eps2_direct"] = eps2_num
# spatial deficit: sup_l [ (1/4) ln(l/eps2) - S_2(l) ]
ds = max(0.25 * np.log(l / eps2) + logpurity_from_corr(infinite_corr(l)) for l in range(1, 200))
print("   spatial deficit delta_s = sup_l [(c/4) ln(l/eps2) - S_2(l)] = %.5f" % ds)
out["delta_s"] = ds

# ---------------------------------------------------------------- 2. seam overlap, universal ratio, doubling defect
print("\n   L    L D(L)     4 L D/pi     p0=|<0_2L|0_L 0_L>|^2   p0/(2 pi eps2/L)^(1/4)   p0/Tr rho^2_{L/2}   [2^(1/4)=%.6f]" % 2 ** 0.25)
tab = []
for L in (8, 16, 32, 64, 128, 256, 512, 1024, 2048):
    W, EL = seam_orbitals(L)
    U2L, E2L, e2, V2, s2 = ring_ground(2 * L, L)
    sign, logdet = np.linalg.slogdet(U2L.T @ W)
    p0 = np.exp(2 * logdet)
    UL = W[:L, :L // 2]
    C = UL @ UL.T
    pur = purity_from_corr(C[:L // 2, :L // 2])
    D = E2L - 2 * EL
    tab.append(dict(L=L, DL=D * L, p0=p0, ratio_eps=p0 / (2 * np.pi * eps2 / L) ** 0.25, ratio_pur=p0 / pur))
    print("%5d  %.8f  %.8f  %.6e  %.6f  %.6f" % (L, D * L, 4 * L * D / np.pi, p0, tab[-1]["ratio_eps"], tab[-1]["ratio_pur"]))
out["overlap_table"] = tab

# ---------------------------------------------------------------- 3. exact identities at one size: purities, equipartition
L = 64
W, EL = seam_orbitals(L)
h2 = hop_matrix(2 * L, -1.0)
T = shift_matrix(2 * L, -1.0)
UL = W[:L, :L // 2]; C = UL @ UL.T
errG = 0.0; errK = 0.0; q = None
Tr = np.eye(2 * L)
for r in range(L):
    A = W.T @ Tr @ W                      # overlap matrix of Omega with T^r Omega
    g = np.linalg.det(A)
    p = purity_from_corr(C[:r, :r]) if r > 0 else 1.0
    errG = max(errG, abs(g - p))
    # <Omega|(H - 2E_L) T^r|Omega> = det(A) [tr(A^{-1} W^T h T^r W) - 2 E_L]   (one-body operator between Slater states)
    k = g * (np.trace(np.linalg.solve(A, W.T @ h2 @ Tr @ W)) - 2 * EL)
    if r == 0:
        q = k
    else:
        errK = max(errK, abs(k))
    Tr = T @ Tr
print("\nL=%d: max_r |<Omega|T^r|Omega> - Tr rho_r^2| = %.2e ;  q_L = %.10f (2/(L sin(pi/L)) = %.10f) ; max_{r!=0} |<Omega|(H-2E_L)T^r|Omega>| = %.2e"
      % (L, errG, q, 2 / (L * np.sin(np.pi / L)), errK))
out["identities_L64"] = dict(gram_err=errG, q=q, equipartition_err=errK)

# ---------------------------------------------------------------- 4. the time-like twist correlator: Phi_L(tau) = -ln <Omega|exp(-tau(H_2L - 2E_L))|Omega>
def Phi_L(L, taus, J=1.0):
    """Stable evaluation by imaginary-time propagation of the orbitals with QR re-orthonormalization."""
    N = L // 2
    UL, EL, _, _, _ = ring_ground(L, N, J)
    W = np.zeros((2 * L, 2 * N)); W[:L, :N] = UL; W[L:, N:] = UL
    e, V = np.linalg.eigh(hop_matrix(2 * L, -1.0, J))
    X = V.T @ W
    res = []; logn = 0.0; t_prev = 0.0
    for t in taus:
        dt = t - t_prev
        nsub = max(1, int(np.ceil(dt * (e[-1] - e[0]) / 2 / 20.0)))     # keep each factor exp(-dt/2 * bandwidth) > e^-20
        for _ in range(nsub):
            X = np.exp(-(dt / nsub) * (e - e[0]) / 2)[:, None] * X
            X, R = np.linalg.qr(X)
            logn += np.sum(np.log(np.abs(np.diag(R))))
        t_prev = t
        # F = ||exp(-tau h/2) Omega||^2 = exp(2 logn) * exp(-tau (N_tot e_0 - 2E_L))
        res.append(-(2 * logn - t * (e[0] * 2 * N - 2 * EL)))
    return np.array(res), EL

Lbig = 2048
taus = np.array([0.05, 0.1, 0.13, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128])
Phi, EL = Phi_L(Lbig, taus)
qinf = 2 / np.pi
print("\nL=%d:   tau     Phi(tau)   Phi/tau (<= q = %.6f)   Phi - (1/4)ln[(L/(pi eps2)) sinh(pi tau/L)]   tau*(col 4)" % (Lbig, qinf))
ph = []
for t, P in zip(taus, Phi):
    cft = 0.25 * np.log((Lbig / (np.pi * eps2)) * np.sinh(np.pi * t / Lbig))
    ph.append(dict(tau=float(t), Phi=float(P), Phi_over_tau=float(P / t), cft=float(cft), diff=float(P - cft)))
    print("  %7.2f  %.6f  %.6f  %+.6f  %+.4f" % (t, P, P / t, P - cft, t * (P - cft)))
out["Phi_table"] = ph
# time-like deficit on a fine grid
tf = np.exp(np.linspace(np.log(0.02), np.log(200), 400))
Pf, _ = Phi_L(1024, tf)
defc = 0.25 * np.log((1024 / (np.pi * eps2)) * np.sinh(np.pi * tf / 1024)) - Pf
i = np.argmax(defc)
delta_t = defc[i]
kappa = 4 * qinf * eps2
print("time-like deficit delta_t = sup_tau [(c/4) ln(v tau/eps2) - Phi] = %.5f at tau = %.3f" % (delta_t, tf[i]))
print("kappa = 4 q eps2/(c v) = %.6f  >=  exp(-1 - 4 delta_t/c) = %.6f ;   Lambda = v/eps2 = %.4f ;  c Lambda/4 = %.4f, q = %.4f"
      % (kappa, np.exp(-1 - 4 * delta_t), 1 / eps2, 1 / (4 * eps2), qinf))
print("sup_tau Phi/tau over the CFT branch alone: (c Lambda/4)/e = %.4f  > q : the leading form cannot hold down to tau = e/Lambda = %.3f" % (1 / (4 * np.e * eps2), np.e * eps2))
out["kappa_XX"] = kappa; out["delta_t"] = float(delta_t); out["tau_at_delta_t"] = float(tf[i])

# finite-size form over the whole range of tau/L
Ls = 256
taus2 = np.array([4, 8, 16, 32, 64, 128, 256, 512, 1024.0])
Phi2, EL2 = Phi_L(Ls, taus2)
E2L = ring_ground(2 * Ls, Ls)[1]
D = E2L - 2 * EL2
print("\nL=%d:   tau    Phi_L(tau)   CFT (1/4)ln[(L/(pi eps2)) sinh(pi tau/L)]   difference ;   D(L) = %.8f, pi/(4L) = %.8f" % (Ls, D, np.pi / (4 * Ls)))
fs = []
for t, P in zip(taus2, Phi2):
    cft = 0.25 * (np.log(Ls / (np.pi * eps2)) + np.pi * t / Ls + np.log1p(-np.exp(-2 * np.pi * t / Ls)) - np.log(2))
    fs.append(dict(tau=float(t), Phi=float(P), cft=float(cft)))
    print("  %7.1f  %.6f  %.6f  %+.6f" % (t, P, cft, P - cft))
out["Phi_finite_L256"] = fs

# space-time correlator F_L(tau, r) = <Omega|T^r exp(-tau(H-2E_L))|Omega> against the isotropic CFT form
Ls = 512
W, EL = seam_orbitals(Ls)
e, V = np.linalg.eigh(hop_matrix(2 * Ls, -1.0))
T = shift_matrix(2 * Ls, -1.0)
print("\nL=%d:  tau   r    F_L(tau,r)     CFT [ (pi eps2/L)^2 / (sin^2(pi r/L) + sinh^2(pi tau/L)) ]^(1/8)    ratio" % Ls)
st = []
for t in (4.0, 16.0):
    Et = (V * np.exp(-t * (e - e[0]))[None, :]) @ V.T
    for r in (0, 8, 9, 32, 33, 128):
        A = W.T @ np.linalg.matrix_power(T, r) @ Et @ W
        sgn, ld = np.linalg.slogdet(A)
        F = sgn * np.exp(ld - t * (e[0] * Ls - 2 * EL))
        cft = ((np.pi * eps2 / Ls) ** 2 / (np.sin(np.pi * r / Ls) ** 2 + np.sinh(np.pi * t / Ls) ** 2)) ** 0.125
        st.append(dict(tau=t, r=r, F=float(F), cft=float(cft)))
        print("  %5.1f %4d   %.6f    %.6f    %.4f" % (t, r, F, cft, F / cft))
out["spacetime"] = st

# zero-momentum energy flux: Y(tau) = sum_r F_L(tau, r) has slope -q at tau = 0 (exact) and, in the scaling window,
#   -dY/dtau = 2 sqrt(pi) v [Gamma(c/8+1/2)/Gamma(c/8)] (eps2/(v tau))^(c/4)     (README eq. (27)); finite-L CFT sum used below
from scipy.special import gamma as Gam
Ls = 256
W, EL = seam_orbitals(Ls)
e, V = np.linalg.eigh(hop_matrix(2 * Ls, -1.0))
T = shift_matrix(2 * Ls, -1.0)
def Ysum(t):
    Et = (V * np.exp(-t * (e - e[0]))[None, :]) @ V.T
    X = Et @ W
    tot = 0.0
    for r in range(Ls):
        sgn, ld = np.linalg.slogdet(W.T @ X)
        tot += sgn * np.exp(ld - t * (e[0] * Ls - 2 * EL))
        X = T @ X
    return tot
def Ycft(t):
    r = np.arange(Ls)
    return np.sum(((np.pi * eps2 / Ls) ** 2 / (np.sin(np.pi * r / Ls) ** 2 + np.sinh(np.pi * t / Ls) ** 2)) ** 0.125)
print("\nL=%d:  tau   -dY/dtau (exact)   -dY/dtau (CFT sum at this L)   L=inf form 2 sqrt(pi) G(5/8)/G(1/8) (eps2/tau)^(1/4)   [q_L = %.6f at tau = 0]" % (Ls, 2 / (Ls * np.sin(np.pi / Ls))))
kz = []
for t in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
    h = 1e-3 * t
    ex = -(Ysum(t + h) - Ysum(t - h)) / (2 * h)
    cf = -(Ycft(t + h) - Ycft(t - h)) / (2 * h)
    inf = 2 * np.sqrt(np.pi) * Gam(0.625) / Gam(0.125) * (eps2 / t) ** 0.25
    kz.append(dict(tau=t, exact=float(ex), cft=float(cf), inf=float(inf)))
    print("  %6.2f   %.6f   %.6f   %.6f" % (t, ex, cf, inf))
out["k0_flux"] = kz

# ---------------------------------------------------------------- 5. weight of the first excited level of the 2L ring in the seam state
print("\nweight of the first excited level (energy 2 pi v/L above the 2L ground state) in the seam state, relative to p0 (CFT: c/4)")
lvl = []
for L in (32, 64, 128, 256, 512):
    W, EL = seam_orbitals(L)
    e, V = np.linalg.eigh(hop_matrix(2 * L, -1.0))
    N = L
    B = V.T @ W
    occ = list(range(N))
    s0, l0 = np.linalg.slogdet(B[occ, :])
    gap = 2 * np.pi / L
    holes = [i for i in range(N) if e[N] - e[i] < 1.5 * gap + 1e-12]
    parts = [j for j in range(N, 2 * L) if e[j] - e[N - 1] < 1.5 * gap + 1e-12]
    cand = [((i,), (j,)) for i in holes for j in parts]
    cand += [(i2, j2) for i2 in combinations(holes, 2) for j2 in combinations(parts, 2)]
    tot = 0.0
    for hs, ps in cand:
        dE = sum(e[j] for j in ps) - sum(e[i] for i in hs)
        if abs(dE - gap) < 0.2 * gap:
            o = [x for x in occ if x not in hs] + list(ps)
            s1, l1 = np.linalg.slogdet(B[o, :])
            tot += np.exp(2 * (l1 - l0))
    lvl.append(dict(L=L, level1_total=tot))
    print("  L=%4d   sum_{level 1} p_n/p_0 = %.6f   (CFT c/4 = 0.25)" % (L, tot))
out["level1"] = lvl

# ---------------------------------------------------------------- 6. two decoupled XX chains with different velocities (d = 4 stack)
print("\nstack XX(J=1) (x) XX(J=0.3), d = 4: every seam quantity factorizes; check of the multi-velocity formulas")
L = 512
Dst = 0.0
for J in (1.0, 0.3):
    N = L // 2
    EL_ = ring_ground(L, N, J)[1]; E2_ = ring_ground(2 * L, L, J)[1]
    Dst += E2_ - 2 * EL_
print("  L D(L) = %.6f ;  pi (v1+v2)/4 = %.6f   (arithmetic sum of velocities)" % (L * Dst, np.pi * 1.3 / 4))
tau = np.array([2.0, 8.0, 32.0, 128.0, 512.0, 2048.0, 8192.0])
P1, _ = Phi_L(L, tau, 1.0)
P2, _ = Phi_L(L, tau, 0.3)
stk = []
for t, a, b in zip(tau, P1, P2):
    cft = sum(0.25 * (np.log(L / (np.pi * eps2)) + np.pi * v * t / L + np.log1p(-np.exp(-2 * np.pi * v * t / L)) - np.log(2)) for v in (1.0, 0.3))
    stk.append(dict(tau=float(t), Phi=float(a + b), cft=float(cft)))
    print("  tau=%7.1f  Phi_stack = %.6f   sum_a (c_a/4) ln[(L/(pi eps2)) sinh(pi v_a tau/L)] = %.6f   diff %+.5f" % (t, a + b, cft, a + b - cft))
print("  for 1 << tau << L/v: Phi_stack = (c/4) ln(v_g tau/eps2) with the GEOMETRIC mean v_g = sqrt(0.3) = %.4f" % np.sqrt(0.3))
out["stack"] = dict(LD=L * Dst, target=np.pi * 1.3 / 4, table=stk)

json.dump(out, open("xx_twist.json", "w"), indent=1)
