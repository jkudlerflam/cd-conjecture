"""Toy band: spinless fermions, H = sum_x [-t1 (c+_{x+1} c_x + h.c.) + tau (e^{i phi} c+_{x+2} c_x + h.c.)] + V sum n_x n_{x+1}
eps(k) = -2 t1 cos k + 2 tau cos(2k - phi). For tau > t1/4 the band is a double well: at low filling two pockets
(4 Fermi points). phi = 0 is reciprocal (eps(k) = eps(-k)): Cooper pair transfer (0,3)<->(1,2) exactly resonant.
phi != 0 cannot be gauged away (gauge k -> k+a changes phi -> phi - 2a only together with a phase on t1) and
gives pair-sum mismatch q = |k0 + k3 - k1 - k2|.
Fermi points sorted k0<k1<k2<k3 in (-pi, pi]."""
import numpy as np
from scipy.optimize import brentq

T1, TAU = 1.0, 1.0


def eps(k, phi, t1=T1, tau=TAU):
    return -2 * t1 * np.cos(k) + 2 * tau * np.cos(2 * k - phi)


def deps(k, phi, t1=T1, tau=TAU):
    return 2 * t1 * np.sin(k) - 4 * tau * np.sin(2 * k - phi)


def fermi(phi, nu, t1=T1, tau=TAU, N=400001):
    """Fermi points (sorted), signed velocities, eF at filling nu (particles per site)."""
    kk = np.linspace(-np.pi, np.pi, N, endpoint=False)
    e = eps(kk, phi, t1, tau)
    eF = np.sort(e)[int(round(nu * N))]
    # refine eF so that occupied measure = 2 pi nu exactly
    def crossings(eF):
        f = e - eF
        idx = np.where(np.sign(f) != np.sign(np.roll(f, -1)))[0]
        ks = []
        for i in idx:
            a, b = kk[i], kk[i] + 2 * np.pi / N
            ks.append(brentq(lambda x: eps(x, phi, t1, tau) - eF, a, b, xtol=1e-15))
        return np.array(ks)
    def measure(eF):
        ks = crossings(eF)
        v = deps(ks, phi, t1, tau)
        # occupied interval starts where v<0 (entering below eF) and ends where v>0
        m = 0.0
        for kq, vq in zip(ks, v):
            m += kq if vq > 0 else -kq
        return (m % (2 * np.pi)) if len(ks) else 0.0
    eF = brentq(lambda x: measure(x) - 2 * np.pi * nu, eF - 0.05, eF + 0.05, xtol=1e-14)
    ks = np.sort((crossings(eF) + np.pi) % (2 * np.pi) - np.pi)
    return ks, deps(ks, phi, t1, tau), eF


def mismatch(ks):
    w = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
    return float(w(ks[0] + ks[3] - ks[1] - ks[2]))


if __name__ == "__main__":
    for nu in (0.2, 0.25, 0.3):
        for phi in (0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6):
            ks, v, eF = fermi(phi, nu)
            print(nu, phi, np.round(ks, 4), np.round(v, 3), round(eF, 3), "q=%.4f" % mismatch(ks) if len(ks) == 4 else "")
