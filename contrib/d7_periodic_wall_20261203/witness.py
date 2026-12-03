"""Search for weak backgrounds with the maximal number 2(n-1) of leading Fermi points.

The leading symbol H(k) = M + e^{ik} T + e^{-ik} T^T has T e_{n-1} = 0, so
f(k) = det H(k) = sum_{|j| <= n-1} c_j e^{ijk}.  2(n-1) zeros require the lower harmonics
to be small next to c_{n-1} (all roots of z^{n-1} f on the unit circle imply
|c_j| <= binom(2n-2, n-1+j) |c_{n-1}|).  Strategy: solve c_0 = c_1 = ... = c_{n-2} = 0
(2n-3 real equations) in the chosen controls by least squares, then detune by a small
amount (including an imaginary exchange) to split the momentum pair sums, and keep the
detuning that maximises the smallest pair-sum chord while 2(n-1) simple roots survive.
Units: u = max|T|.  Usage: [TOP=t] python3 witness.py n key1 key2 ...  (keys from bloch.CTRL;
TOP < n-1 cancels only harmonics 0..TOP-1 and aims at 2 TOP zeros)
"""
import json, os, sys, itertools
import numpy as np
from scipy.optimize import least_squares, minimize
from bloch import blocks, profiles, det_fourier, det_fourier_mp, roots_on_circle, count_sign_changes, symbol, CTRL

HERE = os.path.dirname(os.path.abspath(__file__))


def pair_gap(ks):
    s = sorted(((a + b) % (2 * np.pi)) for a, b in itertools.combinations_with_replacement(ks, 2))
    g = [s[i + 1] - s[i] for i in range(len(s) - 1)] + [s[0] + 2 * np.pi - s[-1]]
    return 2 * np.sin(min(g) / 2)


class Problem:
    def __init__(self, n, keys, Db=None):
        M, Ts = blocks(n, Db)
        self.u = abs(Ts[0]).max()
        self.M = M / self.u
        self.Ts = [T / self.u for T in Ts]
        if Db is None:
            self.Ts = self.Ts[:1]
        self.n, self.keys, self.P = n, keys, profiles(n)
        self.R = n * len(self.Ts)
        self.hp = n >= 4

    def C(self, x):
        return self.M + sum(xi * self.P[k] for xi, k in zip(x, self.keys))

    def coeffs(self, x):
        if self.hp:
            return det_fourier_mp(self.C(x), self.Ts)
        return det_fourier(self.C(x), self.Ts)

    def lower(self, x, top):
        c = self.coeffs(x)
        R = self.R
        v = [c[R].real] + [f(c[R + j]) for j in range(1, top) for f in (np.real, np.imag)]
        return np.array(v)

    def roots(self, x):
        ks, _ = roots_on_circle(self.coeffs(x), 1e-9)
        return ks


def cancellation_points(prob, top, tries=200, seed=0):
    rng = np.random.default_rng(seed)
    sols = []
    for t in range(tries):
        x0 = rng.normal(size=len(prob.keys)) * 10 ** rng.uniform(-3, 0.5)
        r = least_squares(lambda x: prob.lower(x, top), x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        c = prob.coeffs(r.x)
        ctop = abs(c[prob.R + top])
        if np.abs(r.fun).max() < 1e-6 * ctop and not any(np.allclose(r.x, s, rtol=1e-6, atol=1e-9) for s, _ in sols):
            sols.append((r.x, ctop))
    return sols


def detune(prob, x0, want, scale, tries=400, seed=1):
    rng = np.random.default_rng(seed)
    best = (0.0, None, None)
    def score(x):
        ks = prob.roots(x)
        if len(ks) != want:
            return 0.0
        return pair_gap(ks)
    for t in range(tries):
        d = rng.normal(size=len(x0)) * scale * 10 ** rng.uniform(-3, 0)
        s = score(x0 + d)
        if s > best[0]:
            best = (s, x0 + d, prob.roots(x0 + d))
    if best[1] is not None:
        r = minimize(lambda x: -score(x), best[1], method="Nelder-Mead",
                     options=dict(maxiter=3000, xatol=1e-14, fatol=1e-14,
                                  initial_simplex=[best[1]] + [best[1] + scale * 1e-2 * e for e in np.eye(len(x0))]))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, prob.roots(r.x))
    return best


def main():
    n = int(sys.argv[1])
    keys = tuple(sys.argv[2:]) or ("mu", "kRre", "kRim")
    prob = Problem(n, keys)
    top = int(os.environ.get("TOP", n - 1))      # cancel harmonics 0..top-1, aim at 2*top zeros
    sols = cancellation_points(prob, top)
    print("n", n, "keys", keys, "cancellation points found:", len(sols), flush=True)
    results = []
    for x, ctop in sols:
        ks = prob.roots(x)
        # detuning scale: size of controls that changes the lower harmonics by ~|c_top|
        J = np.array([(prob.lower(x + 1e-7 * e, top) - prob.lower(x - 1e-7 * e, top)) / 2e-7 for e in np.eye(len(x))]).T
        sc = ctop / max(np.linalg.norm(J, 2), 1e-300)
        gap, xb, kb = detune(prob, x, 2 * top, sc)
        nsc = count_sign_changes(prob.C(xb), prob.Ts)[0] if xb is not None else None
        print(" x*", np.array2string(x, precision=6), "|c_top|", "%.3e" % ctop, "roots at x*", len(ks),
              "| detuned pair chord %.3e" % gap, "sign changes", nsc, flush=True)
        results.append(dict(x_star=x.tolist(), c_top=ctop, detune_scale=sc, best_pair_chord=gap,
                            x=None if xb is None else xb.tolist(), roots=None if kb is None else kb.tolist(),
                            sign_changes=nsc))
    results.sort(key=lambda r: -r["best_pair_chord"])
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    json.dump(dict(n=n, keys=keys, top=top, unit=prob.u, results=results),
              open(os.path.join(HERE, "data", "witness_n%d_top%d_%s.json" % (n, top, "_".join(keys))), "w"), indent=1)


if __name__ == "__main__":
    main()
