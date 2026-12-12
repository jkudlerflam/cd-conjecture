"""Cd63b finite Bethe checks. Run with python3 check_bethe.py."""

import sys
sys.dont_write_bytecode = True
from check_ed import spin_energy  # sets the linear algebra thread limits

from math import acos, asin, pi, sqrt

import numpy as np
from scipy.linalg import solve


def centered(N, m):
    return (np.arange(m) - (m - 1) / 2) / N


def solve_roots(N, levels, c):
    """Solve the real equations, J=1. The initial guess uses a stretched XX grid."""
    s = sqrt(1 - c*c)
    d = 1 - 2*c*c
    y = (1 - acos(c)/pi) * np.arcsinh(np.tan(2*pi*levels))
    for step in range(30):
        diff = y[:, None] - y[None, :]
        p = 2 * np.arctan((s / (1 + c)) * np.tanh(y))
        theta = 2 * np.arctan((c / s) * np.tanh(diff))
        res = (p + np.sum(theta, axis=1)/N) / (2*pi) - levels
        a = s / (pi * (np.cosh(2*y) + c))
        K = 2*c*s / (N*pi*(np.cosh(2*diff) + d))
        G = np.diag(a + K.sum(axis=1)) - K
        step_y = solve(G, res, assume_a="pos")
        if np.max(np.abs(step_y)) < 2.e-11 and np.max(np.abs(res)) < 2.e-14:
            break
        y -= step_y
        y = (y - y[::-1])/2
    else:
        raise ArithmeticError((N, c, levels.size, np.max(np.abs(res))))
    err = np.max(np.abs(res))
    assert err < 1.e-12 and np.all(np.diff(y) > -1.e-11), (N, c, err, y)
    E = -N*c/4 + np.sum(c - np.cos(p))
    v = solve(G, 2*pi*a*np.sin(p), assume_a="pos")
    return E, y, v, err


def test_interpolation(N, levels, split, y, v, c):
    """Test the level sums, the right half-line bound and signed variation."""
    s = sqrt(1 - c*c)
    m = y.size
    d, q = 1 - 2*c*c, 2*asin(c)/pi
    beta = 1 - split/2
    idx = np.arange(m)
    rho = N * ((1-q)/4 + q*m/(2*N) - levels[::-1])
    offset = np.where(idx % 2 == 0, beta, 1-beta)
    assert np.allclose(rho, (1-q)*(N-2*m)/4 + idx + offset, atol=5.e-11,
                       rtol=0.)
    S = rho**2 * np.cumsum((1/rho**2)[::-1])[::-1]
    assert np.all(S <= np.where(idx % 2 == 0, rho + 1.5*beta,
                                1.5*rho) + 1.e-9)
    lam = 2.25 if c <= 1/3 else 2.
    C = (2*c*s/pi) * ((33+25*d)/32 + (lam-2)/2)
    assert C <= min(2/5, 2*(1-q)/3) + 1.e-12
    assert np.all(C*S <= rho - q*idx + 1.e-9)

    # The right excess decreases between consecutive roots. At a repeated
    # root use the whole group. The first row of the group contains all ties.
    roots = y[::-1]
    r = np.exp(2*(roots[None, :] - roots[:, None]))
    r = np.triu(r)
    assert np.max(r - rho[:, None]/rho[None, :]) < 3.e-9
    excess = (2*c/N)*np.exp(2*roots)*np.sum(
        r*(1-2/(1+2*d*r+r*r)), axis=1)
    use = np.r_[True, np.diff(roots) < -1.e-10]
    assert np.all(excess[use] <= 1/(lam*(1+c*np.exp(-2*roots[use]))) + 3.e-9)
    # From the interpolation formula, k(+infinity,y)=2 c exp(2y).
    weights = 2*c*np.exp(2*y)/N
    right = (2*pi*s + weights @ v)/(1 + weights.sum())
    dv = np.diff(np.r_[-right, v, right])
    assert np.max(np.abs(v)) <= 2*pi*s + 2.e-10
    amp = lam/(lam-1)
    assert np.sum(np.abs(dv)) <= 4*amp*pi*s + 1.e-8
    assert max(np.maximum(dv, 0).sum(), -np.minimum(dv, 0).sum()) <= 2*(amp+1)*pi*s + 1.e-8
    signed = (v[1::2] - v[::2]).sum()
    assert abs(signed) <= 2*(amp+1)*pi*s + 1.e-8
    return float(signed)


def main():
    cs = [0., .013, .225, .46, .6, 1/sqrt(2), 1/3, 1/3+1.e-9]
    errmax = eddiff = dupdiff = slopediff = 0.
    edn = checks = paths = 0
    worst, arg = -1., None
    for N in range(2, 13):
        for c in cs:
            for m in range(1, N//2 + 1):
                e, _, _, err = solve_roots(N, centered(N, m), c)
                exact, _, _ = spin_energy(N, m, -1., 0., -c)
                eddiff = max(eddiff, abs(e - exact))
                errmax = max(errmax, err)
                edn += 1
    assert eddiff < 2.e-9
    print(f"{edn} spin-sector comparisons, largest |Bethe - ED|/J={eddiff:.3g}")

    for L in (2, 3, 4, 7, 11, 12, 17, 30, 63, 100, 255, 512):
        for c in cs:
            s = sqrt(1 - c*c)
            for n in sorted({1, max(1, L//4), max(1, L//2 - 1), L//2}):
                old = centered(L, n)
                e, x, _, err = solve_roots(L, old, c)
                errmax = max(errmax, err)
                base = np.repeat(old, 2)
                direction = np.tile([-1., 1.], n)/(4*L)
                for split in (0., .125, .5, .875, 1.):
                    levels = base + direction*split
                    e2, y, v, err = solve_roots(2*L, levels, c)
                    errmax = max(errmax, err)
                    signed = test_interpolation(2*L, levels, split, y, v, c)
                    paths += 1
                    if split == 0.:
                        dupdiff = max(dupdiff, abs(e2 - 2*e),
                                      np.max(abs(y - np.repeat(x, 2))))
                    if split == .5 and L <= 30:
                        h = 1.e-4
                        ep, em = [solve_roots(2*L, levels + a*h*direction, c)[0]
                                  for a in (1., -1.)]
                        slopediff = max(slopediff, abs((ep-em)/(2*h) - signed/(4*L)))
                    if split == 1.:
                        assert np.allclose(levels, centered(2*L, 2*n))
                        value = L*abs(e2 - 2*e)
                        bound = (1.4 if c <= 1/3 else 1.5) * pi*s
                        assert value <= bound + 1.e-7, (L, n, c, value)
                        assert bound <= sqrt(2)*pi + 1.e-12
                        if c == 0.:
                            free = -np.sin(pi*n/L)/np.sin(pi/L)
                            assert abs(free - e) < 1.e-10
                        if value > worst:
                            worst, arg = float(value), (L, n, c)
                        checks += 1
    assert dupdiff < 2.e-9 and slopediff < 1.e-7
    print(f"{checks} sector doublings up to L=512, {paths} points along the splits")
    print(f"largest scaled absolute defect / J={worst:.12f} at (L,n,c)={arg}")
    print(f"max counting residual={errmax:.3g}, duplication error={dupdiff:.3g}")
    print(f"max slope discrepancy for L<=30={slopediff:.3g}")


if __name__ == "__main__":
    main()
