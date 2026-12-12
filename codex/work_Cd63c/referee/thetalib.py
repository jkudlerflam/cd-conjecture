"""Referee implementation of the elliptic parametrization of PROOF.md Sections 2-5,
written from the formulas in the text (not from the authors' scripts)."""
import numpy as np
from scipy.optimize import root

pi = np.pi
JT = 60


def H(z, P, d=0):
    j = np.arange(JT)
    w = 2*(-1.0)**j*np.exp(-2*P*(j+0.5)**2)
    k = 2*j+1
    z = np.asarray(z, dtype=complex)[..., None]
    if d == 0: return np.sum(w*np.sin(k*z), -1)
    if d == 1: return np.sum(w*k*np.cos(k*z), -1)
    if d == 2: return np.sum(-w*k*k*np.sin(k*z), -1)


def Th(z, P, d=0):
    j = np.arange(1, JT)
    w = 2*(-1.0)**j*np.exp(-2*P*j**2)
    k = 2*j
    z = np.asarray(z, dtype=complex)[..., None]
    if d == 0: return 1+np.sum(w*np.cos(k*z), -1)
    if d == 1: return np.sum(-w*k*np.sin(k*z), -1)
    if d == 2: return np.sum(-w*k*k*np.cos(k*z), -1)


def h0(z, P): return H(z, P)*Th(z, P)
def r(z, P): return H(z, P)/Th(z, P)
def dr(z, P): return (H(z, P, 1)*Th(z, P)-H(z, P)*Th(z, P, 1))/Th(z, P)**2


def couplings(P, g):
    """(A,B,C,c0,Mu) of eq (9) in the R-matrix units."""
    rg = r(g, P).real
    Mu = (dr(0, P)/rg).real
    A = Mu/2*(1+rg**2); B = Mu/2*(1-rg**2)
    C = (dr(g, P)/(2*rg)).real
    c0 = ((H(g, P, 1)*Th(g, P)+H(g, P)*Th(g, P, 1))/(2*h0(g, P))).real
    return A, B, C, c0, Mu


def Rmat(u, P, g):
    pref = Th(g, P)*Th(u, P)*Th(u+g, P)/Th(0, P)
    a = pref*r(u+g, P); b = pref*r(u, P); c = pref*r(g, P); d = pref*r(g, P)*r(u, P)*r(u+g, P)
    R = np.zeros((4, 4), complex)
    R[0, 0] = R[3, 3] = a; R[1, 1] = R[2, 2] = b; R[1, 2] = R[2, 1] = c; R[0, 3] = R[3, 0] = d
    return R


# ---- counting equation (16)-(18) ----
def prim(x, alpha):
    t = np.tan(alpha/2)
    if not np.isfinite(t) or abs(t) > 1e15: return 0*x
    return np.arctan(np.tanh(x)/t)/pi


def _K(D):
    return int(np.ceil(30/D))+2


def p_per(x, alpha, D, K=None):
    K = _K(D) if K is None else K
    x = np.asarray(x, float)
    out = 0*x
    for j in range(-K, K+1):
        out = out+prim(x+j*D, alpha)-prim(j*D+0*x, alpha)
    return out


def a_line(x, alpha):
    q = np.exp(-2*np.abs(x))
    return np.sin(alpha)*2*q/(pi*(1-2*np.cos(alpha)*q+q*q))


def a_per(x, alpha, D, K=None):
    K = _K(D) if K is None else K
    x = np.asarray(x, float)
    return sum(a_line(x+j*D, alpha) for j in range(-K, K+1))


def mT(N, P):
    return (N//2, P) if N % 2 == 0 else (N, 2*P)


def solve_roots(N, P, g, steps=40, x0=None, g0=pi/2):
    """Continue the symmetric ordered solution of (18) from gamma=g0 (default free point)."""
    m, T = mT(N, P)
    I = np.arange(1, m+1)-(m+1)/2
    def resid(x, gg):
        return N*p_per(x, gg, P)-p_per(x[:, None]-x[None, :], 2*gg, T).sum(1)-I
    if x0 is None:
        # free point: Z = N p_{pi/2,P}; solve monotone 1d equations
        x = np.zeros(m)
        for i in range(m):
            lo, hi = -T/2, T/2
            for _ in range(200):
                mid = (lo+hi)/2
                if N*p_per(mid, pi/2, P) < I[i]: lo = mid
                else: hi = mid
            x[i] = (lo+hi)/2
        x0 = x
    x = x0.copy()
    for gg in np.linspace(g0, g, steps+1)[1:]:
        sol = root(resid, x, args=(gg,), tol=1e-14)
        x = sol.x
        if np.max(np.abs(resid(x, gg))) > 1e-9 or np.any(np.diff(x) <= 0):
            raise RuntimeError(f"continuation failed N={N} P={P} g={gg}")
    return x


def F_bethe(N, P, g, x):
    m, T = mT(N, P)
    A, B, C, c0, Mu = couplings(P, g)
    return N*c0-2*pi*np.sum(a_per(x, g, T))


def tstar(z, N, P, g, x):
    m, T = mT(N, P)
    kap = (-1)**N
    gfun = h0 if N % 2 == 0 else H
    q = lambda w: np.prod([gfun(w-1j*xj, P) for xj in x], axis=0)
    return (h0(z+g/2, P)**N*q(z-g)+kap*h0(z-g/2, P)**N*q(z+g))/q(z)


def e_bulk(P, g, npts=4001):
    """e = c0 - 2 pi int_P a_{g,P} rho, rho = periodized (b0/2pi) sech(b0 x)."""
    A, B, C, c0, Mu = couplings(P, g)
    b0 = pi/g
    x = np.linspace(-P/2, P/2, npts)
    rho = sum(b0/pi*np.exp(-b0*np.abs(x+j*P))/(1+np.exp(-2*b0*np.abs(x+j*P))) for j in range(-_K(P), _K(P)+1))
    f = a_per(x, g, P)*rho
    integral = np.trapezoid(f, x) if hasattr(np, 'trapezoid') else np.trapz(f, x)
    return c0-2*pi*integral
