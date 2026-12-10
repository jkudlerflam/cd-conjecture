"""Exact soliton spatial decay rate of the XYZ analogue of contrib/quartet_lock_bound_20261125 from Baxter's solution.

Analogue (xyz_calib.py, q = 0):  H = sum_j [(1+g) Sx Sx + (1-g) Sy Sy + Delta Sz Sz],  Delta = 0.4285.
A pi rotation about z on odd sites and the relabelling x <-> y give
  H = -((1-g)/4) sum_j [ s^x s^x + Jy s^y s^y + Jz s^z s^z ],  Jy = (1+g)/(1-g),  Jz = -Delta/(1-g)   (Pauli s),
which is in the domain Jy >= 1 >= |Jz| of the elliptic parametrization (Ercolessi, Evangelisti, Franchini, Ravanini,
arXiv:1201.6367, Eqs. 7-8, 19; Baxter; Johnson, Krinsky and McCoy 1973):
  Jy = cn(i lam) dn(i lam) / (1 - k sn^2(i lam)),  Jz = -(1 + k sn^2(i lam)) / (1 - k sn^2(i lam)),
  mu = pi lam / I(k'),  nome x = exp(-mu I(k') / (2 I(k))),  k1 = th2^2/th3^2 (x),  k2 = (1 - k1')/(1 + k1'),
  kappa = 1/xi = -(1/2) ln k2     (mu <= pi/2: no bound states).
Checks run below: (i) at Jz = 0 kappa equals artanh(g), the exact zero-energy spatial decay of one Jordan-Wigner fermion
of the XY chain; (ii) at g = 0.2 kappa = 0.07978 against M = 0.0798 from DMRG parity splittings (mass_gap.py);
(iii) the scaling limit kappa -> Delta_s / v."""
import mpmath as mp, sys
mp.mp.dps = 30
DELTA = 0.4285
def couplings(k, lam):
    kp = mp.sqrt(1 - k ** 2)   # sn(i u, k) = i sc(u, k'), cn(i u, k) = nc(u, k'), dn(i u, k) = dc(u, k')
    sn, cn, dn = (mp.ellipfun(f, lam, m=kp ** 2) for f in ('sn', 'cn', 'dn'))
    return dn / (cn ** 2 + k * sn ** 2), -(cn ** 2 - k * sn ** 2) / (cn ** 2 + k * sn ** 2)
def solve(Jy, Jz, guess=None):
    if guess is None:
        best = None
        for i in range(45):
            k = 0.001 * 1.18 ** i
            if k >= 1: break
            K = mp.ellipk(1 - k ** 2)
            for f in range(1, 80):
                a, b = couplings(k, f / 80 * K); e = (a - Jy) ** 2 + (b - Jz) ** 2
                if best is None or e < best[0]: best = (e, k, f / 80 * K)
        guess = best[1:]
    k, lam = mp.findroot(lambda k, l: [couplings(k, l)[0] - Jy, couplings(k, l)[1] - Jz], guess)
    assert 0 < k < 1 and 0 < lam <= mp.ellipk(1 - k ** 2), (k, lam)
    return k, lam
def kappa_mu(k, lam):
    I, Ip = mp.ellipk(k ** 2), mp.ellipk(1 - k ** 2)
    mu = mp.pi * lam / Ip; x = mp.exp(-mu * Ip / (2 * I))
    k1 = mp.jtheta(2, 0, x) ** 2 / mp.jtheta(3, 0, x) ** 2; k1p = mp.sqrt(1 - k1 ** 2)
    return -mp.log((1 - k1p) / (1 + k1p)) / 2, mu, k1
def kappa(g, delta=DELTA, guess=None):
    k, lam = solve((1 + g) / (1 - g), -delta / (1 - g), guess)
    return kappa_mu(k, lam)[0], (k, lam)
def spinon_gap(g, k, lam, delta=DELTA):
    """Delta E_free of arXiv:1201.6367 Eq. 16 times J = (1-g)/4.  Read off a converted PDF; the scaling check below shows
    that this expression is the one-soliton gap (its ratio to v kappa tends to 1), so it is used only for that check."""
    kap, mu, k1 = kappa_mu(k, lam); l = 2 * mp.sqrt(k) / (1 + k); lp = mp.sqrt(1 - l ** 2)
    return 2 * (1 - g) / 4 / mp.ellipk(l ** 2) * mp.ellipfun('sn', 2 * mp.ellipk(lp ** 2) * mu / mp.pi, m=lp ** 2) * mp.ellipk(k1 ** 2) * mp.sqrt(1 - k1 ** 2)
if __name__ == '__main__':
    print('(i) free-fermion check, Delta = 0:')
    for g in (0.3, 0.1, 0.03):
        kap, _ = kappa(g, delta=0.0)
        print(f'    g = {g}: kappa = {float(kap):.12f}   artanh(g) = {float(mp.atanh(g)):.12f}')
    gam = mp.acos(DELTA); v = mp.pi * mp.sin(gam) / (2 * gam); K = mp.pi / (2 * (mp.pi - gam)); B = 1 / (2 - 1 / K)
    print(f'\nDelta = {DELTA}: gamma/pi = {float(gam / mp.pi):.6f}, K = {float(K):.4f}, x = 1/K = {float(1 / K):.4f}, v = {float(v):.6f}, '
          f'field-theory exponent 1/(2 - x) = {float(B):.4f}')
    print('(ii, iii) exact kappa = 1/xi against the mass law used in REPORT 9.224, M = 0.0798 (g/0.2)^{1/(2-x)} with x = 1/0.780:')
    print('      g     mu/pi    kappa_exact   xi_exact   xi_law   xi_law/xi_exact   local exponent   Delta_s/(v kappa)')
    Blaw = 1 / (2 - 1 / 0.780); prev = None; guess = None
    for g in (0.2, 0.1, 0.05, 0.032, 0.0219, 0.0195, 0.0118, 0.0072, 0.0044, 0.0024, 0.001):
        kap, guess = kappa(g, guess=guess); mu = kappa_mu(*guess)[1]
        law = 0.0798 * (g / 0.2) ** Blaw
        loc = '' if prev is None else f'{float(mp.log(kap / prev[1]) / mp.log(g / prev[0])):.4f}'
        r = spinon_gap(g, *guess) / (v * kap)
        print(f'  {g:7.4f}  {float(mu / mp.pi):.5f}  {float(kap):.6e}  {float(1 / kap):9.1f}  {1 / law:7.1f}  {float(kap / law):10.4f}  {loc:>14s}  {float(r):12.4f}')
        prev = (g, kap)
