"""Necessary-condition scan: can a control family give 2(n-1) leading Fermi points?

If z^{n-1} det H(z) (degree 2(n-1)) has all its roots on the unit circle, then
|c_j| <= binom(2n-2, n-1+j) |c_{n-1}| for every j  (expand c_{n-1} prod (z - z_a), |z_a| = 1).
We minimise  Phi(x) = max_j |c_j| / (binom(2n-2, n-1+j) |c_{n-1}|)  over the controls x;
Phi_min > 1 means no control in the family reaches 2(n-1) (numerical: local minimisation
from many starts, not a global proof).  The Fourier coefficients are computed at 60 digits
from the exact block centres (witness_mp.Sym): at n = 4, |c_3| ~ 1e-13 of the entries and
binary64 is not reliable.  The number of unit-circle roots (mpmath polyroots) is recorded
at the ten best points.
Usage: python3 scan_necessary.py n starts maxiter key1 key2 ...
"""
import json, os, sys, time
from math import comb
import numpy as np
import mpmath as mp
from scipy.optimize import minimize
from witness_mp import Sym, load_leading, DPS

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    n, starts, maxiter = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    keys = tuple(sys.argv[4:])
    mp.mp.dps = DPS
    t0 = time.time()
    M, T, u = load_leading(n)
    sym = Sym(M, T, list(keys))
    R = n - 1

    def phi(x):
        c = sym.coeffs([mp.mpf(float(v)) for v in x])
        top = abs(c[R])
        if top == 0:
            return np.inf
        return float(max(abs(c[j]) / comb(2 * R, R + j) for j in range(0, R)) / top)

    rng = np.random.default_rng(0)
    vals = []
    for s in range(starts):
        x0 = rng.normal(size=len(keys)) * 10 ** rng.uniform(-3, 0.5)
        r = minimize(lambda x: np.log(phi(x)), x0, method="Nelder-Mead",
                     options=dict(maxiter=maxiter, xatol=1e-14, fatol=1e-10))
        vals.append((float(np.exp(r.fun)), r.x.tolist()))
        print(s, "%.4e" % vals[-1][0], flush=True)
    vals.sort()
    roots = [len(sym.roots([mp.mpf(float(v)) for v in x])) for _, x in vals[:10]]
    out = dict(n=n, keys=keys, starts=starts, maxiter=maxiter, phi_min=vals[0][0], x_min=vals[0][1],
               ten_best=[v for v, _ in vals[:10]], unit_circle_roots_at_ten_best=roots,
               seconds=round(time.time() - t0, 1))
    print(json.dumps(out))
    json.dump(out, open(os.path.join(HERE, "data", "scan_necessary_n%d_%s.json" % (n, "_".join(keys))), "w"), indent=1)


if __name__ == "__main__":
    main()
