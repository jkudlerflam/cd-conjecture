"""Referee: Q_L on the strip -1/sqrt2 <= Jz/J <= 0.
(1) random bonds in the class (random J, DM angle, sign of Jp, Delta, B), M by
    numerical gauge optimization (M_opt), L = 2..Lmax against 2L;
(2) adversarial: for each L maximize sup_B Q over (Delta, alpha0) by a grid
    followed by Nelder-Mead (sup over B is exact, via breakpoints).
Usage: python3 q_scan.py [Lmax_random] [Lmax_adv] [Lmin_adv]   (Lmax_random<2 skips the random part)
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from ed_core import sector_energies, bond_matrix, M_opt, E_of_B, sup_over_B, half_range_M

BOUND = 2 * np.sqrt(2) * np.pi + 4 * (np.sqrt(2) - 1)


def bound_L(L, Delta):
    c = -Delta; s = np.sqrt(1 - c * c); b = 1.4 if c <= 1 / 3 else 1.5
    return 2 * np.pi * s * b + 2 * L * np.tan(np.pi / (4 * L))


def params(J, Delta, a0):
    # Jp + i D = -J e^{i a0}
    return -J * np.cos(a0), -J * np.sin(a0), J * Delta


def random_test(Lmax, nper, rng):
    worst = 0
    for L in range(2, Lmax + 1):
        t0 = time.time(); mx = -np.inf; arg = None
        for k in range(nper):
            J = np.exp(rng.normal())
            Delta = -rng.uniform(0, 1 / np.sqrt(2)) if k > 1 else (0.0 if k == 0 else -1 / np.sqrt(2))
            a0 = rng.uniform(0, 2 * np.pi)
            Bs = rng.choice([0.0, rng.normal() * 0.3 * J, rng.normal() * J, rng.normal() * 3 * J])
            Jp, D, Jz = params(J, Delta, a0)
            GL = sector_energies(L, Jp, D, Jz)
            G2 = sector_energies(2 * L, Jp, D, Jz)
            M = M_opt(bond_matrix(Jp, D, Jz, Bs), starts=3, rng=rng)
            Q = L * (E_of_B(G2, 2 * L, Bs) - 2 * E_of_B(GL, L, Bs)) / M
            Qsup = sup_over_B(GL, G2, L, Jp, D, Jz)
            assert M >= J / 2 - 1e-9
            assert Q <= Qsup + 1e-9
            if Qsup > bound_L(L, Delta) + 1e-9:
                print("VIOLATION", L, Delta, a0, Qsup)
            if Qsup > mx:
                mx, arg = Qsup, (round(Delta, 4), round(a0, 4))
        worst = max(worst, mx)
        print(f"random L={L:2d} n={nper}: max sup_B Q = {mx:.6f} at (Delta,a0)={arg}; "
              f"claimed bound at that point {bound_L(L, arg[0]):.3f}  [{time.time()-t0:.1f}s]", flush=True)
    return worst


def adversarial(L, rng, ngrid=(7, 13), nstart=3, maxiter=300):
    cache = {}

    def negQ(x):
        Delta = -np.clip(x[0], 0, 1 / np.sqrt(2)); a0 = x[1] % (2 * np.pi)
        key = (round(Delta, 12), round(a0, 12))
        if key not in cache:
            Jp, D, Jz = params(1.0, Delta, a0)
            GL = sector_energies(L, Jp, D, Jz)
            G2 = sector_energies(2 * L, Jp, D, Jz)
            cache[key] = -sup_over_B(GL, G2, L, Jp, D, Jz)
        return cache[key]

    grid = [(c, a) for c in np.linspace(0, 1 / np.sqrt(2), ngrid[0])
            for a in np.linspace(0, 2 * np.pi, ngrid[1], endpoint=False)]
    vals = sorted(((negQ(np.array(g)), g) for g in grid))
    best = (-vals[0][0], vals[0][1])
    for v, g in vals[:nstart]:
        r = minimize(negQ, np.array(g), method='Nelder-Mead',
                     options=dict(xatol=1e-6, fatol=1e-10, maxiter=maxiter))
        if -r.fun > best[0]:
            best = (-r.fun, (float(np.clip(r.x[0], 0, 1 / np.sqrt(2))), float(r.x[1] % (2 * np.pi))))
    return best


if __name__ == "__main__":
    Lr = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    La = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    rng = np.random.default_rng(2026)
    L0 = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    if Lr >= 2:
        w = random_test(Lr, 40, rng)
        print(f"random: overall max {w:.6f} vs uniform bound {BOUND:.6f}")
    for L in range(L0, La + 1):
        t0 = time.time()
        q, (c, a0) = adversarial(L, rng) if L <= 6 else adversarial(L, rng, (4, 8), 1, 60)
        Jp, D, Jz = params(1.0, -c, a0)
        _, Bst = sup_over_B(sector_energies(L, Jp, D, Jz), sector_energies(2 * L, Jp, D, Jz), L, Jp, D, Jz, True)
        print(f"adversarial L={L}: sup Q = {q:.6f} at c=-Delta={c:.5f}, alpha0/pi={a0/np.pi:.5f}, B*={Bst:.5f}; "
              f"claimed bound {bound_L(L, -c):.3f}  [{time.time()-t0:.1f}s]", flush=True)
