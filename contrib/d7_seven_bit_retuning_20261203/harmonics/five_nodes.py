"""Search five prescribed reciprocal roots using the four real controls and mass.

With T_j the first-kind Chebyshev polynomials, T_5 divides the determinant
exactly when F_0=F_1=F_2=0, F_3=F_7 and F_4=F_6. A mass interpolant is
used solely to locate solutions. Refine the resulting decimals on the physical
symbol before interpreting roots or margins.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy import fft, optimize

from branches import Inverse


class MassPanel:
    def __init__(self, lo, hi, degree=12, equations="five", nodes=None):
        pole = 2 * np.cos(np.pi/9)
        self.log_lo, self.log_hi = np.log(np.array([lo, hi])-pole)
        self.pole = pole
        self.sign_symmetric = nodes is None or np.allclose(np.sort(nodes), -np.sort(nodes)[::-1],
                                                          rtol=0, atol=1e-14)
        if nodes is not None:
            target = cheb.chebfromroots(nodes)
            remainders = np.zeros((5,8))
            for j, poly in enumerate(np.diag([1.] + [2.]*7)):
                residue = cheb.chebdiv(poly, target)[1]
                remainders[:len(residue),j] = residue
        samples = []
        for theta in np.pi*(np.arange(degree+1)+.5)/(degree+1):
            inv = Inverse(7, self.mass(np.cos(theta)))
            rows = inv.tab.copy()
            if nodes is not None:
                rows = remainders @ rows
            elif equations == "five":
                rows[3] -= rows[7]
                rows[4] -= rows[6]
                rows = rows[:5]
            else:
                # Four higher constraints and one remaining low harmonic,
                # searching near points where the sixth harmonic could survive.
                rows[5] -= rows[7]
                rows = rows[[int(equations), 2, 3, 4, 5]]
            samples.append(rows/np.max(abs(rows), axis=1)[:, None])
        self.mass_series = fft.dct(np.asarray(samples), type=2, axis=0)/(degree+1)
        self.mass_series[0] /= 2
        self.deriv_series = cheb.chebder(self.mass_series)
        self.power = inv.powers
        pos = {tuple(e): i for i, e in enumerate(self.power)}
        self.lower = np.array([[pos.get(tuple(e-u), 0) for e in self.power]
                               for u in np.eye(4, dtype=int)])
        self.cache_key = None

    def mass(self, h):
        return self.pole + np.exp((self.log_hi+self.log_lo+h*(self.log_hi-self.log_lo))/2)

    def where(self, mass):
        return (2*np.log(mass-self.pole)-self.log_hi-self.log_lo)/(self.log_hi-self.log_lo)

    def evaluate(self, w):
        if self.cache_key is None or not np.array_equal(self.cache_key, w):
            self.cache_key = w.copy()
            h, x = w[0], w[1:]
            coeff = cheb.chebval(h, self.mass_series)
            dx = np.ones((4, 8))
            dx[:, 1:] = np.cumprod(np.broadcast_to(x[:, None], (4, 7)), axis=1)
            mono = np.prod(dx[np.arange(4), self.power], axis=1)
            self.values = coeff @ mono
            self.jac = np.column_stack((cheb.chebval(h, self.deriv_series) @ mono,
                                        coeff @ (self.power.T * mono[self.lower]).T))
        return self.values, self.jac

    def solve(self, h, x):
        with np.errstate(all="ignore"):
            res = optimize.root(lambda w: self.evaluate(w)[0], [h, *x],
                                jac=lambda w: self.evaluate(w)[1],
                                tol=3e-11, options={"maxfev": 160})
        if not np.all(np.isfinite(res.x)) or abs(res.x[0]) > 1.025:
            return None
        y, jac = self.evaluate(res.x)
        try:
            correction = np.linalg.solve(jac, y)
        except np.linalg.LinAlgError:
            return None
        if max(abs(correction)) > 2e-7 or np.max(abs(res.x[1:])) > 100:
            return None
        mass, x = self.mass(res.x[0]), res.x[1:]
        if self.sign_symmetric and x[np.argmax(abs(x))] < 0:
            x = -x
        return mass, x


def search(knots, input_paths, trials, seed, equations, output, nodes=None):
    rng = np.random.default_rng(seed)
    source = [row for path in input_paths for row in json.loads(path.read_text())]
    hits = []
    for lo, hi in zip(knots, knots[1:]):
        panel = MassPanel(lo, hi, equations=equations, nodes=nodes)
        seeds = [(rng.uniform(-.97, .97), rng.normal(size=4)*10**rng.uniform(-1.7, .5))
                 for _ in range(trials)]
        for row in source:
            h = panel.where(row["mass"])
            if -1.5 <= h <= 1.5:
                for kind in ("low", "high"):
                    seeds.extend((np.clip(h, -.98, .98), r["x"]) for r in row[kind])
        results = []
        for h, x in seeds:
            hit = panel.solve(h, x)
            if hit is None:
                continue
            mass, y = hit
            if any(abs(mass-m)<1e-5 and np.linalg.norm(y-z)<1e-4
                   for m,z in results):
                continue
            results.append((mass,y))
            inv = Inverse(7, mass)
            fourier = inv.tab @ inv.monomials(y)
            record = dict(mass=mass, normalized=y.tolist(), controls=(inv.scale*y).tolist(),
                          fourier=fourier.tolist(), method=equations)
            if nodes is not None:
                record["nodes"] = nodes
            hits.append(record)
            output.write_text(json.dumps(hits, indent=1)+"\n")
        print((lo,hi), len(seeds), len(results),
              [(round(m,7), np.round(y,4).tolist()) for m,y in results][:6], flush=True)
    output.write_text(json.dumps(hits, indent=1)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--knots", type=float, nargs="+", required=True)
    p.add_argument("--inputs", type=Path, nargs="*", default=[])
    p.add_argument("--trials", type=int, default=125)
    p.add_argument("--seed", type=int, default=18857)
    p.add_argument("--equations", choices=("five","0","1"), default="five")
    p.add_argument("--nodes",type=float,nargs=5)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    search(args.knots, args.inputs, args.trials, args.seed, args.equations, args.output, args.nodes)
