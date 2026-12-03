"""Locate reciprocal branches with F0 through F3 zero, or F2,F3,F4 zero and F5=F7.

The mass panels and the two four-equation systems supply starting points
for the five-constraint physical refinement.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy import optimize

OLD = Path(__file__).resolve().parents[2] / "d7_larger_n_20261129" / "inverse_search"
sys.path.insert(0, str(OLD))
from five_pairs6 import shifted
from inverse import Inverse
from partial import candidates


class LowBranch:
    """The physical n=7 reciprocal equations F_0=...=F_3=0."""

    def __init__(self, mass):
        self.inv = Inverse(7, mass)
        self.rows = self.inv.tab[:4] / self.inv.scales[:4, None]
        self.jrows = (self.inv.dtab[:4] / self.inv.scales[:4, None, None]).reshape(16, -1)

    def fit(self, guess):
        def fun(x):
            return self.rows @ self.inv.monomials(x)

        def jac(x):
            return (self.jrows @ self.inv.monomials(x)).reshape(4, 4)

        fit = optimize.root(fun, guess, jac=jac, tol=1e-10, options={"maxfev": 250})
        x = fit.x
        if not np.all(np.isfinite(x)) or np.max(abs(x)) > 100:
            return None
        try:
            correction = np.linalg.solve(jac(x), fun(x))
        except np.linalg.LinAlgError:
            return None
        if np.linalg.norm(correction) > 3e-7 * (1 + np.linalg.norm(x)):
            return None
        return x if x[np.argmax(abs(x))] > 0 else -x

    def record(self, x):
        f = self.inv.tab @ self.inv.monomials(x)
        return dict(x=x.tolist(), controls=(self.inv.scale*x).tolist(),
                    fourier=[float(a) for a in f])


def unique(xs, x):
    return all(min(np.linalg.norm(x-y), np.linalg.norm(x+y)) >
               1e-4 * (1 + np.linalg.norm(x)) for y in xs)


def scan(masses, random_starts, seed, output):
    rng = np.random.default_rng(seed)
    low, report = [], []
    for mass in masses:
        eq = LowBranch(mass)
        high, _ = candidates(shifted(shifted(eq.inv)), seed)
        inherited = list(low)
        low = []
        starts = rng.normal(size=(random_starts, 4)) * 10**rng.uniform(-1.9, .5, (random_starts, 1))
        for guess in [*inherited, *high, *starts]:
            x = eq.fit(guess)
            if x is not None and unique(low, x):
                low.append(x)
        report.append(dict(mass=mass, low=[eq.record(x) for x in low],
                           high=[eq.record(x) for x in high]))
        output.write_text(json.dumps(report, separators=(",", ":")) + "\n")
        ratios = [abs(r["fourier"][4]/r["fourier"][5]) for r in report[-1]["low"]
                  if r["fourier"][5]]
        print(mass, len(low), len(high), min(ratios, default=None), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses", type=float, nargs="+", required=True)
    parser.add_argument("--starts", type=int, default=170)
    parser.add_argument("--seed", type=int, default=70237)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    scan(args.masses, args.starts, args.seed, args.output)
