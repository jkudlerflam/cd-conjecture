"""Referee: symbolic and numerical checks of the scalar inequalities in PROOF.md
sections 5-6 and 8 (independent of check_algebra.py)."""
import numpy as np
import sympy as sp

t, d, u, z = sp.symbols('t d u z', real=True)
F = t * (2 + t / (t + d) - 4 * t**2 / (t**2 + 2 * d * t + 1))
expr = sp.together((33 + 25 * d - 32 * F))
num, den = sp.fraction(expr)
# claimed: (1+z)^3 (t+d)(t^2+2dt+1)(33+25d-32F) = P0 + z P1 + z^2 P2 + z^3 P3, t=u+1, d=z/(1+z)
lhs = sp.expand(sp.simplify(((1 + z)**3 * (t + d) * (t**2 + 2 * d * t + 1) * (33 + 25 * d - 32 * F))
                            .subs({t: u + 1, d: z / (1 + z)})))
P0 = 32*u**4 + 161*u**3 + 195*u**2 + 68*u + 2
P1 = 96*u**4 + 380*u**3 + 375*u**2 + 54*u - 4
P2 = 96*u**4 + 277*u**3 + 112*u**2 - 136*u + 24
P3 = 32*u**4 + 58*u**3 - 68*u**2 - 72*u + 80
print("polynomial identity in section 6:", sp.simplify(lhs - (P0 + z*P1 + z**2*P2 + z**3*P3)) == 0)
print("P3 factorization:", sp.expand(2*(u+2)*((16*u+sp.Rational(71,3))*(u-sp.Rational(5,6))**2 + u/3 + sp.Rational(385,108))) - P3 == 0)
print("P2 lower bound poly - (112u^2-62u+9) using u^3>=3v^2u-2v^3, v=3/10:",
      sp.expand(P2 - 277*(u**3 - (3*sp.Rational(9,100)*u - 2*sp.Rational(27,1000))) - (112*u**2 - 62*u + 9)))
# numeric sup of 32F-(33+25d) over t>=1, d in [0,1]
tt = np.concatenate([np.linspace(1, 20, 20001), np.geomspace(20, 1e6, 2000)])
worst = -1e9
for dd in np.linspace(0, 1, 401):
    Fv = tt * (2 + tt / (tt + dd) - 4 * tt**2 / (tt**2 + 2 * dd * tt + 1))
    worst = max(worst, np.max(32 * Fv - (33 + 25 * dd)))
print(f"max over grid of 32F(t,d)-(33+25d) = {worst:.5f} (must be <= 0)")
# (18) directly with the exact B_T, all c on the strip
worst18 = -1e9
for c in np.linspace(1e-4, 1 / np.sqrt(2), 300):
    eta = np.arccos(c); s = np.sin(eta); dd = 1 - 2 * c * c; lam = 2 * c * s / np.pi
    ell = 9 / 4 if c <= 1 / 3 else 2.0
    C = lam * ((33 + 25 * dd) / 32 + (ell - 2) / 2)
    q = 1 - 2 * eta / np.pi
    assert C <= min(0.4, 2 * (1 - q) / 3) + 1e-15, (c, C)
    r = np.linspace(1e-6, 1, 4000)
    BT = lam / np.sqrt(1 - dd**2 + 1e-300) * (np.arctan((r + dd) / np.sqrt(1 - dd**2)) - np.arctan(dd / np.sqrt(1 - dd**2))) if dd < 1 else lam * r / (1 + r)
    H = 1 - 2 / (1 + 2 * dd * r + r * r)
    worst18 = max(worst18, np.max((ell * lam * r * H + BT - C * r * r) / r**2))
print(f"(18) max of (l lam r H + B_T - C r^2)/r^2 over c, r in (0,1] = {worst18:.5f} (must be <= 0)")
# (16)/(17) brute force over a*, beta, j
worst16 = -1e9; worst17 = -1e9
for a_s in np.concatenate([[0.0], np.geomspace(1e-3, 50, 60)]):
    for beta in np.linspace(0.5, 1, 21):
        for m in (2, 4, 6, 10, 40, 200):
            j = np.arange(m)
            rho = np.where(j % 2 == 0, a_s + j + beta, a_s + j + 2 - beta)
            for jj in range(m):
                S = np.sum((rho[jj] / rho[jj:]) ** 2)
                bnd = rho[jj] + 1.5 * beta if jj % 2 == 0 else 1.5 * rho[jj]
                worst16 = max(worst16, S - bnd)
                for q in (0.0, 0.25, 0.5):
                    C = min(0.4, 2 * (1 - q) / 3)
                    worst17 = max(worst17, C * S - (rho[jj] - q * jj))
print(f"(16) max S_j - bound = {worst16:.4f};  (17) max C S_j - (rho_j - q j) = {worst17:.4f} (both must be <= 0)")
# sigma' >= -2 sigma and U >= sigma/2 for random root sets (counting density)
rng = np.random.default_rng(3); worst14 = 0
for _ in range(200):
    c = rng.uniform(0, 1 / np.sqrt(2)); eta = np.arccos(c); s = np.sin(eta); dd = 1 - 2 * c * c; lam = 2 * c * s / np.pi
    N = rng.integers(2, 40); y = rng.normal(size=rng.integers(1, N + 1)) * 3
    x = np.linspace(-15, 15, 30001)
    sig = s / (np.pi * (np.cosh(2 * x) + c)) + (lam / (np.cosh(2 * (x[:, None] - y[None, :])) + dd)).sum(1) / N
    dlog = np.gradient(np.log(sig), x)
    worst14 = min(worst14, dlog.min() + 2)
print(f"min over random root sets of sigma'/sigma + 2 = {worst14:.2e} (must be >= 0 up to grid error)")
