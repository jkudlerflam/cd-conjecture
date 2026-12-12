"""Referee: independent Bethe-ansatz checks of PROOF.md sections 2-7.

Conventions are taken from PROOF.md eq. (3) and re-validated here against ED
(ed_core.sector_H with Jp=-J, D=0, Jz=-Jc).  J = 1 throughout.
"""
import sys, time
import numpy as np
from ed_core import sector_H, lowest


class Model:
    def __init__(self, c):
        self.c = c
        self.eta = np.arccos(c)
        self.s = np.sin(self.eta)
        self.d = 1 - 2 * c * c
        self.lam = 2 * c * self.s / np.pi
        self.q = 1 - 2 * self.eta / np.pi

    def p(self, x): return 2 * np.arctan(np.tan(self.eta / 2) * np.tanh(x))
    def th(self, x): return 2 * np.arctan(self.c / self.s * np.tanh(x))
    def a(self, x): return self.s / (np.pi * (np.cosh(2 * x) + self.c))
    def T(self, x): return self.lam / (np.cosh(2 * x) + self.d)
    def eps(self, x): return -np.pi * self.s * self.a(x)
    def epsp(self, x): return 2 * np.pi * np.sin(self.p(x)) * self.a(x)


def solve(mod, N, t, y0=None, tol=1e-14):
    m = len(t)
    if y0 is None:
        u = np.clip(2 * np.pi * np.asarray(t) / mod.eta * 0.999, -0.999, 0.999)
        y0 = np.arctanh(np.tan(u * mod.eta / 2) / np.tan(mod.eta / 2))
    y = np.array(y0, float)

    def F(y):
        dy = y[:, None] - y[None, :]
        return mod.p(y) / (2 * np.pi) + mod.th(dy).sum(1) / (2 * np.pi * N) - t

    def Phi(y):  # potential whose gradient is F (up to constants)
        # numerically integrate not needed: use residual norm for line search
        return np.sum(F(y) ** 2)

    for it in range(200):
        r = F(y)
        if np.max(np.abs(r)) < tol:
            break
        dy = y[:, None] - y[None, :]
        Tm = mod.T(dy) / N
        G = np.diag(mod.a(y) + Tm.sum(1)) - Tm
        step = np.linalg.solve(G, r)
        lam = 1.0
        f0 = np.sum(r ** 2)
        while lam > 1e-6:
            yn = y - lam * step
            if np.sum(F(yn) ** 2) < f0:
                break
            lam /= 2
        y = yn
    return y, np.max(np.abs(F(y)))


def centered(N, m):
    return (np.arange(1, m + 1) - (m + 1) / 2) / N


def energy(mod, N, y):
    return -N * mod.c / 4 + np.sum(mod.eps(y))


def F_bethe(mod, N, m):
    if m == 0:
        return -N * mod.c / 4
    m = min(m, N - m)
    y, res = solve(mod, N, centered(N, m))
    return energy(mod, N, y)


def check_vs_ed(Nmax=14):
    worst = 0
    for c in (0.0, 0.2, 1 / 3, 0.5, 0.65, 1 / np.sqrt(2)):
        mod = Model(c)
        for N in range(2, Nmax + 1):
            for m in range(0, N // 2 + 1):
                e_ed = lowest(sector_H(N, m, -0.5, -c))
                e_b = F_bethe(mod, N, m)
                worst = max(worst, abs(e_ed - e_b))
    print(f"[A] Bethe ground energy (centered levels) vs ED, N=2..{Nmax}, all m<=N/2, 6 values of c: max |diff| = {worst:.2e}")


def split_levels(L, n, h):
    i = np.arange(1, n + 1)
    base = (i - (n + 1) / 2) / L
    t = np.empty(2 * n)
    t[0::2] = base - h / (4 * L)
    t[1::2] = base + h / (4 * L)
    return t


def vfunc(mod, N, y, vj, x):
    k = mod.T(x[:, None] - y[None, :]) / mod.a(x)[:, None]
    kbar = k.sum(1) / N
    w = 2 * np.pi * np.sin(mod.p(x))
    return (w + (k * vj[None, :]).sum(1) / N) / (1 + kbar)


def ell_b(c):
    return (9 / 4, 7 / 5) if c <= 1 / 3 else (2.0, 1.5)


def H_(mod, r):
    return 1 - 2 / (1 + 2 * mod.d * r + r * r)


def split_checks(mod, L, n, hs, xgrid):
    """Return max over h of: Var(v)/(4 pi s l/(l-1)), max R-ratio of (13), max of I-kbar (via R) times l,
    max |rho_j - (15)|, the integrated defect along the path, and Bethe endpoints."""
    N, m = 2 * L, 2 * n
    l, b = ell_b(mod.c)
    out = dict(var=0, r13=0, ikb=0, rho=0, s14=0)
    dE = []
    y = None
    for h in hs:
        t = split_levels(L, n, h)
        y, res = solve(mod, N, t, y0=y)
        assert res < 1e-11, res
        dy = y[:, None] - y[None, :]
        Tm = mod.T(dy) / N
        G = np.diag(mod.a(y) + Tm.sum(1)) - Tm
        v = np.linalg.solve(G, mod.epsp(y))
        dE.append(np.sum(v[1::2] - v[0::2]) / (4 * L))
        vx = vfunc(mod, N, y, v, xgrid)
        var = np.sum(np.abs(np.diff(vx)))
        out['var'] = max(out['var'], var / (4 * np.pi * mod.s * l / (l - 1)))
        # R(z) at the roots and between (13)
        zs = np.concatenate([y, xgrid])
        ys = np.sort(y)
        if mod.c > 0:
            def Rvec(zz):
                M = ys[None, :] <= zz[:, None] + 1e-15
                rr = np.exp(-2 * np.clip(zz[:, None] - ys[None, :], 0, None))
                return 2 * mod.c / N * np.sum(np.where(M, np.exp(2 * ys[None, :]) * H_(mod, rr), 0.0), axis=1)
            R1 = Rvec(zs); R2 = Rvec(-zs)
            out['r13'] = max(out['r13'], np.max(R1 * l * (1 + mod.c * np.exp(-2 * zs))))
            out['ikb'] = max(out['ikb'], np.max((R1 + R2) * l))
        # (15): rho_j = N U(Y_j)
        Y = ys[::-1]
        a_star = (1 - mod.q) * (N - 2 * m) / 4
        beta = 1 - h / 2
        j = np.arange(m)
        rho_pred = np.where(j % 2 == 0, a_star + j + beta, a_star + j + 1 - beta)
        # N U(x) = N int_x^inf a + sum_i int_{x}^inf T(u-y_i) du, closed forms via counting fn limits
        zc = lambda x: mod.p(x) / (2 * np.pi) + mod.th(x - y).sum() / (2 * np.pi * N)
        zinf = (1 - mod.q) / 4 + mod.q * m / (2 * N)
        rho_num = np.array([N * (zinf - zc(Yj)) for Yj in Y])
        out['rho'] = max(out['rho'], np.max(np.abs(rho_num - rho_pred)))
        # (14) e^{2(Y_k - Y_j)} <= rho_j/rho_k for k >= j
        rr = np.exp(2 * (Y[None, :] - Y[:, None])) * rho_num[None, :] / rho_num[:, None]
        mask = np.triu(np.ones((m, m), bool))
        out['s14'] = max(out['s14'], np.max(rr[mask]))
    return out, np.array(dE)


if __name__ == "__main__":
    check_vs_ed(int(sys.argv[1]) if len(sys.argv) > 1 else 14)
