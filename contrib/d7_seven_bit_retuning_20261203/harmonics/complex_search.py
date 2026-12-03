"""Search using independently variable real and imaginary parts of both swaps.

This floating-point search removes the spurious reciprocal component of the
imaginary Fourier equations. The interval checker tests any candidate separately.
"""
import argparse
from itertools import product
import json
from math import comb
from pathlib import Path
import sys

import numpy as np
from scipy import optimize

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "d7_larger_n_20261129" / "inverse_search"))
from inverse import operators


def exponents(max_degree, dim):
    if dim == 0:
        return [()]
    return [(i, *tail) for i in range(max_degree+1)
            for tail in exponents(max_degree-i, dim-1)]


def coefficient_table(mass):
    n = 7
    t, g = operators(n, mass)
    scale = np.linalg.norm(t, 2)
    t = t/scale
    g = list(g) + [np.triu(h, 1)-np.tril(h, -1) for h in g[2:]]
    polys = {0:np.zeros((1, 2*n+1))}
    polys[0][0, n] = 1
    powers = [tuple([0]*6)]
    for row in range(n):
        future = exponents(row+1, 6)
        index = {p:i for i,p in enumerate(future)}
        same = [index[p] for p in powers]
        inc = [[index[tuple(u+v)] for v in np.asarray(powers)]
               for u in np.eye(6, dtype=int)]
        next_level = {}
        for mask, p in polys.items():
            for c in range(n):
                if mask & (1 << c):
                    continue
                target = mask | (1 << c)
                if target not in next_level:
                    next_level[target] = np.zeros((len(future),2*n+1))
                a = next_level[target]
                sign = (-1)**((mask >> (c+1)).bit_count())
                a[same,1:] += sign * t[row,c] * p[:,:-1]
                a[same,:-1] += sign * t[c,row] * p[:,1:]
                for j,h in enumerate(g):
                    if h[row,c]:
                        a[inc[j]] += sign * h[row,c] * p
        powers, polys = future, next_level
    result = polys[(1<<n)-1][:, n:].T.copy()
    result[-1, index[(0,)*6]] = np.linalg.det(t)
    return np.array(powers), result, scale


def chart_equations(powers, table, chart, scheme):
    # (Im L,Im R)=(s, s*t) or (s*t, s). The equations depend on v=s^2.
    # Divide every imaginary equation by s before treating v as a variable.
    imag_degree = powers[:,4]+powers[:,5]
    new = powers.copy()
    new[:,4] = imag_degree//2
    new[:,5] = powers[:,5 if chart == "L" else 4]
    rows = [(5,0),(5,1),(4,0),(4,1),(3,0),(3,1)] if scheme == "high" else [
            (0,0),(1,0),(1,1),(2,0),(2,1),(3,0)]
    chosen = np.zeros((len(rows),len(powers)))
    for j,(q,imag) in enumerate(rows):
        chosen[j] = table[q] * ((imag_degree % 2)==imag) * (-1.)**(imag_degree//2)
    use = np.max(abs(chosen),axis=0)>0
    chosen, new = chosen[:,use], new[use]
    power, locations = np.unique(new, axis=0, return_inverse=True)
    coeffs = np.zeros((len(rows),len(power)))
    for col,i in enumerate(locations):
        coeffs[:,i] += chosen[:,col]
    coeffs /= np.max(abs(coeffs),axis=1)[:,None]
    return power, coeffs


class Equations:
    def __init__(self, powers, coeffs):
        all_powers = {tuple(e) for e in powers}
        unit = np.eye(6,dtype=int)
        for e in powers:
            all_powers.update(tuple(e-u) for u in unit if min(e-u)>=0)
        self.power = np.array(sorted(all_powers))
        index = {tuple(e):i for i,e in enumerate(self.power)}
        self.rows = np.zeros((7,6,len(index)))
        for e, col in zip(powers, coeffs.T):
            self.rows[0,:,index[tuple(e)]] = col
            for d in np.flatnonzero(e):
                self.rows[d+1,:,index[tuple(e-unit[d])]] += e[d]*col
        self.rows = self.rows.reshape(42,-1)
        self.cache = None

    def eval(self, x):
        if self.cache is None or not np.array_equal(x, self.cache):
            self.cache = x.copy()
            p = np.ones((6, 8))
            p[:,1:] = np.cumprod(np.broadcast_to(x[:,None],(6,7)), axis=1)
            mono = np.prod(p[np.arange(6),self.power],axis=1)
            self.result = (self.rows@mono).reshape(7,6)
        return self.result[0], self.result[1:].T

    def fit(self, x):
        with np.errstate(all="ignore"):
            fit = optimize.root(lambda w:self.eval(w)[0], x, jac=lambda w:self.eval(w)[1],
                                tol=3e-11,options={"maxfev":240})
        w = fit.x
        if not np.all(np.isfinite(w)) or not 1e-18 < w[4] < 100 or abs(w[5]) > 1.001:
            return None
        f,j = self.eval(w)
        try:
            step = np.linalg.solve(j,f)
        except np.linalg.LinAlgError:
            return None
        if np.max(abs(step))>3e-6*(1+np.linalg.norm(w)) or np.max(abs(f))>5e-8:
            return None
        return w


def search(masses, starts, seed, output):
    rng = np.random.default_rng(seed)
    hits = []
    last = {}
    for mass in masses:
        powers, table, scale = coefficient_table(mass)
        phase_factor = (1j)**(powers[:,4]+powers[:,5])
        for chart,scheme in product(("L","R"),("high","low")):
            eq = Equations(*chart_equations(powers,table,chart,scheme))
            guesses = []
            for _ in range(starts):
                real = rng.normal(size=4)*10**rng.uniform(-1.7,.4)
                guesses.append([*real, 10**rng.uniform(-4,.4), rng.uniform(-1,1)])
            found = []
            for guess in [*last.get((chart,scheme),[]), *guesses]:
                w = eq.fit(guess)
                if w is None:
                    continue
                if w[np.argmax(abs(w[:4]))] < 0:
                    w[:4] *= -1
                if any(np.linalg.norm(w-v)<2e-5*(1+np.linalg.norm(w)) for v in found):
                    continue
                found.append(w)
                u = np.sqrt(w[4])*np.array([1,w[5]] if chart=="L" else [w[5],1])
                x = np.r_[w[:4],u]
                f = table @ (phase_factor*np.prod(x**powers,axis=1))
                violation = max(abs(f[7-j])/(comb(12,j-1)*abs(f[6])+
                                (12*comb(12,j-1)-comb(12,j)+comb(12,j-2))*abs(f[7]))
                                for j in range(2,8))
                hits.append(dict(mass=mass, chart=chart, scheme=scheme,
                                 controls_mu_eta_reL_reR_imL_imR=(scale*x).tolist(),
                                 maximum_necessary_inequality_ratio=float(violation)))
            last[chart,scheme] = found
        print(mass,len(hits),min([v["maximum_necessary_inequality_ratio"]
                                   for v in hits],default=None),flush=True)
        output.write_text(json.dumps(dict(masses=masses, starts_per_chart_scheme=starts,
                                         seed=seed, hits=hits),indent=1)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--masses", type=float, nargs="+", required=True)
    p.add_argument("--starts", type=int, default=150)
    p.add_argument("--seed", type=int, default=17923)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    search(args.masses, args.starts, args.seed, args.output)
