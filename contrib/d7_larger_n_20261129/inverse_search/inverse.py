"""Inverse Laurent-coefficient search for the seven-state leading symbol.

Literal controls are mu, eta, kappaL, kappaR, in units of tau. Search first
in the reciprocal real subspace, then split its opposite-root pair sums by
small physical imaginary swaps. All root/slope reports here are floating.
"""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import time

import numpy as np
from scipy import linalg, optimize


def operators(n, mass):
    size = n + 1
    h = mass * np.eye(size) - np.eye(size, k=1) - np.eye(size, k=-1)
    a = np.kron(h, np.eye(size)) + np.kron(np.eye(size), h)
    gap = mass - 2 * np.cos(np.pi / (n + 2))
    if gap <= 0:
        raise ValueError("positive one-carrier gap required")
    resolvent = linalg.solve(a, np.eye(size**2), assume_a="pos")
    source = resolvent[:, n * size]
    u = source[:, None] * (np.arange(size**2)[:, None] // size == np.arange(n))
    v = source[:, None] * (np.arange(size**2)[:, None] % size == np.arange(n))
    t = -2 * (u.T @ resolvent @ v)
    weights = 2 / (n + 2) * np.sin(np.pi * np.arange(1, n + 2) / (n + 2))**2
    p = np.array([sum(weights[i + 1:]) for i in range(n)])
    left = np.array([sum(weights[i + 2:]) for i in range(n - 1)])
    right = np.array([sum(weights[:i + 1]) for i in range(n - 1)])
    basis = np.array([np.eye(n), np.diag(p),
                      np.diag(left, 1) + np.diag(left, -1),
                      np.diag(right, 1) + np.diag(right, -1)])
    return t, basis


def onsite(basis, controls):
    m = np.einsum("i,ijk->jk", np.real(controls), basis, dtype=complex)
    for w, h in zip(controls[2:], basis[2:]):
        m += 1j * np.imag(w) * (np.triu(h, 1) - np.tril(h, -1))
    return m


def literal_diagnostics(t, m, samples=256):
    """Independent signed determinant grid, bisection and eigenvector slopes."""
    angles = np.linspace(-np.pi, np.pi, samples + 1)
    phase = np.exp(1j * angles)
    hs = m + phase[:, None, None] * t + phase.conj()[:, None, None] * t.T
    sg = np.linalg.slogdet(hs)[0].real
    roots, slopes, residuals = [], [], []
    for j in np.flatnonzero(sg[1:] * sg[:-1] < 0):
        def symbol(k):
            z = np.exp(1j * k)
            return m + z * t + z.conjugate() * t.T

        k = optimize.brentq(lambda k: np.linalg.det(symbol(k)).real,
                            angles[j], angles[j + 1], xtol=5e-15)
        eig, vecs = linalg.eigh(symbol(k))
        idx = np.argmin(abs(eig))
        z = np.exp(1j * k)
        dk = 1j * (z * t - z.conjugate() * t.T)
        slope = np.vdot(vecs[:, idx], dk @ vecs[:, idx]).real
        roots.append(float(k))
        slopes.append(float(slope))
        residuals.append(float(abs(eig[idx])))
    unit = np.exp(1j * np.array(roots))
    sums = [z * w for z, w in itertools.combinations_with_replacement(unit, 2)]
    def margin(z):
        return min((abs(a - b) for a, b in itertools.combinations(z, 2)),
                   default=0.)
    return dict(count=len(roots), roots=roots, slopes=slopes,
                zero_eigenvalue_residuals=residuals, root_chord=float(margin(unit)),
                pair_chord=float(margin(sums)))


def coefficient_table(t, basis):
    """Expand det(zT+M+T.T/z) by column subsets.

    Keys are (power of z, exponents of the four normalized real controls).
    Each minor using a fixed set of columns takes the leading rows in order.
    Long double protects the small higher Fourier coefficients in the DP.
    """
    n = len(t)
    unit = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    zero = (0, 0, 0, 0)
    parts = {(0, 0, 0, 0, 0): np.longdouble(1)}
    level = {0: parts}
    for row in range(n):
        nxt = {}
        for mask, terms in level.items():
            for col in range(n):
                if mask >> col & 1:
                    continue
                sign = (-1) ** ((mask >> (col + 1)).bit_count())
                out = nxt.setdefault(mask | 1 << col, defaultdict(np.longdouble))
                vals = [(1, zero, t[row, col]), (-1, zero, t[col, row])]
                vals += [(0, e, basis[h, row, col]) for h, e in enumerate(unit)
                         if basis[h, row, col]]
                for shift, expo, weight in vals:
                    coeff = np.longdouble(sign * weight)
                    for key, value in terms.items():
                        new = (key[0] + shift,) + tuple(k + j for k, j in zip(key[1:], expo))
                        out[new] += coeff * value
        level = nxt
    terms = next(iter(level.values()))
    powers = sorted({key[1:] for key in terms})
    table = np.array([[terms[q, *p] for p in powers] for q in range(n + 1)])
    # Use the explicit det itself for the control-independent leading column.
    # np.linalg.slogdet uses pivoting and avoids cancellation among minors.
    table[n, powers.index(zero)] = np.linalg.det(t)
    return np.array(powers), np.asarray(table, dtype=float)


class Inverse:
    def __init__(self, n, mass):
        self.n, self.mass = n, mass
        self.t, self.basis = operators(n, mass)
        self.scale = float(linalg.norm(self.t, 2))
        self.powers, self.tab = coefficient_table(self.t / self.scale, self.basis)
        self.zero_col = np.where(np.sum(self.powers, axis=1) == 0)[0][0]
        self.lead = self.tab[-1, self.zero_col]
        # Highest adjustable coefficient is a homogeneous linear form.
        unit = np.eye(4, dtype=int)
        self.normal = np.array([self.tab[-2, np.all(self.powers == u, axis=1)][0]
                                for u in unit])
        self.kernel = linalg.null_space(self.normal[None, :])
        self.linear_part = self.normal / np.dot(self.normal, self.normal)
        self.scales = np.max(abs(self.tab), axis=1)
        self.dtab = np.zeros((n, 4, len(self.powers)))
        ix = {tuple(x): i for i, x in enumerate(self.powers)}
        for j, m in enumerate(self.powers):
            for a in np.flatnonzero(m):
                k = ix[tuple(m - unit[a])]
                self.dtab[:, a, k] += m[a] * self.tab[:n, j]
        # Integer indexing is faster than a generic repeated real pow.
        self.degrees = np.arange(n + 1)

    def monomials(self, x):
        v = np.ones((4, self.n + 1))
        for j in range(self.n):
            v[:, j + 1] = x * v[:, j]
        return np.prod(v[np.arange(4), self.powers], axis=1)

    def target(self, cosines):
        # Q(z)=prod(z^2-2x_j z+1), Q(z)/z^n has leading harmonic one.
        q = np.array([1.])
        for c in cosines:
            q = np.convolve(q, [1., -2 * c, 1.])
        return self.lead * q[self.n:]

    def fit(self, x0, target, maxfev):
        reduced = self.n - 1
        anchor = self.linear_part * target[-2]
        rows = self.tab[:reduced] / self.scales[:reduced, None]
        jac_rows = self.dtab[:reduced] / self.scales[:reduced, None, None]
        def residual(y):
            mono = self.monomials(anchor + self.kernel @ y)
            return rows @ mono - target[:reduced] / self.scales[:reduced]

        def jac(y):
            mono = self.monomials(anchor + self.kernel @ y)
            return (jac_rows @ mono) @ self.kernel

        y0 = self.kernel.T @ (x0 - anchor)
        method = "lm" if reduced >= len(y0) else "trf"
        fit = optimize.least_squares(residual, y0, jac=jac, method=method,
                                     ftol=3e-15, gtol=3e-15, xtol=3e-15,
                                     max_nfev=maxfev)
        x = anchor + self.kernel @ fit.x
        mismatch = (self.tab @ self.monomials(x) - target) / abs(self.lead)
        return x, float(max(abs(mismatch))), int(fit.nfev)

    def roots(self, x):
        coeff = self.tab @ self.monomials(x)
        coeff[1:] *= 2
        candidates = np.polynomial.chebyshev.chebroots(coeff)
        keep = sorted(c.real for c in candidates if abs(c.imag) < 1e-7 and abs(c.real) < 1)
        return keep

    def chiral_candidates(self, x, all_roots):
        # Keep the rational decimal literals used by an independent verifier.
        real = np.asarray([float(format(v, ".15g")) for v in self.scale * x])
        phases = [1.0, -.56]
        powers = (1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 8, 9, 11, 13)
        if not all_roots:
            powers = (3, 5, 7, 9)
        best = None
        for power in powers:
            controls = real.astype(complex)
            controls[2:] += 1j * np.asarray([float(format(p * 10**-power * self.scale, ".15g"))
                                               for p in phases])
            obs = literal_diagnostics(self.t, onsite(self.basis, controls), samples=512)
            key = (obs["count"], obs["pair_chord"])
            if best is None or key > best[0]:
                best = (key, dict(controls=[v.real for v in controls[:2]]
                                      + [controls[2].real, controls[2].imag,
                                         controls[3].real, controls[3].imag], **obs))
        return best[1]


def targets(n, rng, trial):
    if trial % 2 == 0:
        return np.cos(np.pi * (np.arange(n) + .5) / n)
    # Sample well-separated reciprocal targets with a protected endpoint gap.
    return np.cos(np.pi * (np.arange(n) + rng.uniform(.2, .8, n)) / n)


def calibration():
    inv = Inverse(3, 2.)
    controls = [-.04535390459113089, .02337180918226178,
                -.056099316004715585 + 1.9368137895451866e-6j,
                 .03962946959457919 + 7.4646778345456075e-6j]
    m = onsite(inv.basis, controls)
    obs = literal_diagnostics(inv.t, m)
    assert obs["count"] == 6 and abs(obs["pair_chord"] - .03420262971) < 1e-9
    real = np.real(controls) / inv.scale
    fourier = inv.tab @ inv.monomials(real)
    k = .6153
    est = fourier[0] + 2 * np.cos(k * np.arange(1, 4)) @ fourier[1:]
    direct = np.linalg.det(onsite(inv.basis, real)
                           + inv.t / inv.scale * np.exp(1j * k)
                           + inv.t.T / inv.scale * np.exp(-1j * k)).real
    assert abs(est - direct) < 3e-13
    return dict(calibration_count=obs["count"], calibration_pair_chord=obs["pair_chord"],
                scaled_determinant_check=abs(est - direct), scale=inv.scale)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--masses", type=float, nargs="+", default=[2.])
    parser.add_argument("--trials", type=int, default=12, help="per mass")
    parser.add_argument("--seed", type=int, default=291104)
    parser.add_argument("--maxfev", type=int, default=150)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = time.monotonic()
    summary = dict(method="literal reciprocal Laurent coefficient inversion", n=args.n,
                   seed=args.seed, maxfev=args.maxfev, trials_per_mass=args.trials,
                   calibration=calibration(), masses={})
    for mass in args.masses:
        inv = Inverse(args.n, mass)
        rng = np.random.default_rng(args.seed)
        report = dict(hopping_norm=inv.scale, leading_normalized_harmonic=inv.lead,
                      harmonic_row_norms_inf=inv.scales.tolist(), trials=0,
                      reciprocal_count_hist={}, minimum_target_residual_leading_units=None,
                      best=None)
        best = (0, -1.)
        visited = set()
        summary["masses"][str(mass)] = report
        for trial in range(args.trials):
            cosines = targets(args.n, rng, trial)
            x0 = rng.normal(size=4) * 10**rng.uniform(-1.25, .7)
            x, error, nfev = inv.fit(x0, inv.target(cosines), args.maxfev)
            roots = inv.roots(x)
            count = 2 * len(roots)
            hist = report["reciprocal_count_hist"]
            hist[count] = hist.get(count, 0) + 1
            old = report["minimum_target_residual_leading_units"]
            if old is None or error < old:
                report["minimum_target_residual_leading_units"] = error
            report["trials"] += 1
            cell = tuple(np.round(x, 7))
            if count >= max(2, best[0]) and cell not in visited:
                visited.add(cell)
                cand = inv.chiral_candidates(x, count == 2 * args.n)
                key = (cand["count"], cand["pair_chord"])
                if key > best:
                    best = key
                    report["best"] = dict(trial=trial, cosines=cosines.tolist(),
                                          reciprocal_root_cosines=roots, target_error=error,
                                          nfev=nfev, **cand)
            if best[0] == 2 * args.n and best[1] > 1e-6:
                break
        summary["elapsed_seconds"] = time.monotonic() - started
        args.output.write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps({"mass": mass, "reciprocal_counts": report["reciprocal_count_hist"],
                          "best": best, "elapsed": summary["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    main()
