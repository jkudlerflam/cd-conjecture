"""Locate finite-mass reciprocal n=8 branches on the literal seven-state bond.

The mass interpolation and C coefficient table are for finding seeds only.
Each returned point must be refit on the physical grid before counting roots.
"""
import argparse
import ctypes
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy import fft, optimize

HERE = Path(__file__).resolve().parent
CONTRIB = HERE.parents[1]
sys.path.insert(0, str(CONTRIB / "d7_larger_n_20261129" / "inverse_search"))
from inverse import operators


class FourierTable:
    def __init__(self, n):
        self.n = n
        self.threshold = 2*np.cos(np.pi/(n+2))
        self.powers = np.array(sorted((p for p in itertools.product(range(n+1), repeat=4)
                                      if sum(p) <= n), key=lambda p: (sum(p), p)), dtype=np.int32)
        self.degrees = np.sum(self.powers, axis=1, dtype=np.int32)
        where = {tuple(p): j for j, p in enumerate(self.powers)}
        basis = np.eye(4, dtype=np.int32)
        self.inc = np.array([[where.get(tuple(p+v), -1) for v in basis]
                             for p in self.powers], dtype=np.int32)
        self.lower = np.array([[where.get(tuple(p-v), 0) for p in self.powers]
                               for v in basis])
        self.temp = tempfile.TemporaryDirectory(prefix="d7-reciprocal-fourier-")
        libpath = Path(self.temp.name) / "fourier.so"
        subprocess.run([os.environ.get("CC", "cc"), "-O3", "-std=c99", "-fPIC", "-shared",
                        str(HERE / "coefficients.c"), "-o", str(libpath)], check=True)
        self.lib = ctypes.CDLL(str(libpath))
        ints = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
        floats = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        self.lib.coefficient_table.argtypes = [ctypes.c_int, ctypes.c_int, floats, floats,
                                              ints, ints, floats]
        self.lib.coefficient_table.restype = ctypes.c_int

    def table(self, mass):
        t, basis = operators(self.n, mass)
        scale = np.linalg.norm(t, 2)
        scaled = np.ascontiguousarray(t/scale)
        tab = np.zeros((self.n+1, len(self.powers)))
        status = self.lib.coefficient_table(self.n, len(self.powers), scaled, basis,
                                            self.inc, self.degrees, tab)
        if status:
            raise MemoryError("column-subset table allocation failed")
        tab[-1, 0] = np.linalg.det(scaled)
        return tab, scale

    def monomials(self, x):
        values = np.ones((4, self.n+1))
        values[:, 1:] = np.cumprod(np.broadcast_to(x[:, None], (4, self.n)), axis=1)
        return values[np.arange(4), self.powers].prod(axis=1)


def target_rows(n):
    # On a zero of T5, cos((10-j)k)=-cos(jk) for j=1,...,4.
    rows = np.eye(n+1)[:5].copy()
    for j in range(1, 5):
        if 10-j <= n:
            rows[j, 10-j] = -1
    return rows


class Panel:
    def __init__(self, table, lo, hi, degree):
        self.table = table
        self.logs = np.log([lo, hi])
        self.order = degree+1
        self.angles = np.pi*(np.arange(self.order)+.5)/self.order
        self.basis = target_rows(table.n)
        samples = [self.basis @ table.table(self.mass(np.cos(theta)))[0]
                   for theta in self.angles]
        samples = np.array(samples)
        self.series = fft.dct(samples, type=2, axis=0)/self.order
        self.series[0] /= 2
        self.series /= np.max(abs(samples), axis=(0, 2))[None, :, None]
        self.dseries = cheb.chebder(self.series)
        self.key = None

    def mass(self, h):
        return self.table.threshold + np.exp((self.logs.sum()+h*np.diff(self.logs)[0])/2)

    def evaluate(self, w):
        if self.key is not None and np.array_equal(w, self.key):
            return self.residual, self.jacobian
        self.key = w.copy()
        h, x = w[0], w[1:]
        # A linear extension prevents the root solver from overflowing when
        # the first trial mass falls far outside this panel.
        u = np.clip(h, -1.1, 1.1)
        dh = cheb.chebval(u, self.dseries)
        coeff = cheb.chebval(u, self.series) + (h-u)*dh
        mono = self.table.monomials(x)
        self.residual = coeff @ mono
        grad = (self.table.powers.T * mono[self.table.lower]).T
        self.jacobian = np.column_stack((dh @ mono, coeff @ grad))
        return self.residual, self.jacobian

    def solve(self, w, fixed=False, maxfev=140):
        with np.errstate(all="ignore"):
            if fixed:
                value = lambda x: self.evaluate(np.r_[w[0],x])[0][:4]
                jac = lambda x: self.evaluate(np.r_[w[0],x])[1][:4,1:]
                fit = optimize.root(value,w[1:],jac=jac,tol=5e-11,
                                    options={"maxfev": maxfev})
                final = np.r_[w[0],fit.x]
            else:
                value = lambda x: self.evaluate(x)[0]
                jac = lambda x: self.evaluate(x)[1]
                fit = optimize.root(value,w,jac=jac,tol=5e-11,
                                    options={"maxfev": maxfev})
                final = fit.x.copy()
            if not np.isfinite(final).all() or abs(final[0]) > 1.01 or max(abs(final[1:])) > 50:
                return None
            try:
                correction = np.linalg.solve(jac(fit.x), value(fit.x))
            except (ValueError, np.linalg.LinAlgError):
                return None
            if not np.isfinite(correction).all() or max(abs(correction)) > 3e-7:
                return None
        if final[1:][np.argmax(abs(final[1:]))] < 0:
            final[1:] *= -1
        return final


def distinct(point, saved):
    return all(np.max(abs(point-old)) > 5e-5*(1+np.linalg.norm(point)) for old in saved)


def prior_seeds():
    path = CONTRIB / "d7_seven_bit_retuning_20261203" / "harmonics" / "five_node_solutions.json"
    out = []
    for hit in json.loads(path.read_text())["refined"]:
        t, _ = operators(7, float(hit["mass"]))
        out.append(np.array(hit["real_controls"], dtype=float)/np.linalg.norm(t, 2))
    return out


def scan(args):
    start = time.monotonic()
    table = FourierTable(8)
    # Check both the direct determinant and the high harmonic against its
    # coefficient-table equivalents at a generic physical control tuple.
    tab, scale = table.table(2.)
    x = np.array([.27, -.39, .73, -.09])
    ts, bs = operators(8, 2.)
    z = np.exp(.641j)
    fourier = tab @ table.monomials(x)
    direct = np.linalg.det(np.einsum("i,ijk->jk", x, bs) + (z*ts + z.conjugate()*ts.T)/scale).real
    mismatch = abs(direct - fourier[0] - 2*np.cos(.641*np.arange(1,9)) @ fourier[1:])
    if mismatch > 3e-13:
        raise ArithmeticError(f"literal calibration error {mismatch}")
    rng = np.random.default_rng(args.seed)
    report = {"n": 8, "seed": args.seed, "interpolation_degree": args.degree,
              "random_starts_per_panel": args.starts, "fixed_starts_per_panel": args.fixed_starts,
              "cosine_nodes": "zeros of T5", "calibration_abs_det_mismatch": mismatch,
              "threshold": table.threshold, "panels": [], "seeds": []}
    priors = prior_seeds()
    inherited = []
    for lo, hi in zip(args.gaps, args.gaps[1:]):
        panel = Panel(table, lo, hi, args.degree)
        fixed = []
        for h in [-.7, .7]:
            starts = [*priors, *(w[1:] for w in inherited),
                      *(rng.normal(size=4)*10**rng.uniform(-2.4, .55)
                        for _ in range(args.fixed_starts))]
            for x0 in starts:
                fit = panel.solve(np.r_[h,x0], fixed=True)
                if fit is not None and distinct(fit, fixed):
                    fixed.append(fit)
        trials = [np.r_[rng.uniform(-.96,.96), rng.normal(size=4)*10**rng.uniform(-2.4,.55)]
                  for _ in range(args.starts)]
        trials += [np.r_[h,x] for h in [-.7,0,.7] for x in priors]
        trials += fixed + [np.r_[-.85,x[1:]] for x in inherited]
        final = []
        for w in trials:
            hit = panel.solve(w)
            if hit is None or not distinct(hit,final):
                continue
            final.append(hit)
            mass = panel.mass(hit[0])
            coeffs, unit = table.table(mass)
            f = coeffs @ table.monomials(hit[1:])
            report["seeds"].append({"mass": mass, "controls": (unit*hit[1:]).tolist(),
                                    "normalized": hit[1:].tolist(), "gap_panel": [lo,hi],
                                    "smallest_retained_harmonic": f[5],
                                    "residual_harmonics": (panel.basis @ f).tolist()})
        inherited = [p for p in fixed if p[0] > 0] + final
        print(f"gaps {lo} {hi}: {len(fixed)} fixed, {len(final)} free, "
              f"elapsed {time.monotonic()-start:.2f}s", flush=True)
        report["panels"].append({"gaps": [lo,hi], "fixed": len(fixed), "free_starts": len(trials),
                                 "free_hits": len(final)})
        report["elapsed_seconds"] = time.monotonic()-start
        args.output.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gaps", nargs="+", type=float, required=True)
    p.add_argument("--degree", type=int, default=8)
    p.add_argument("--starts", type=int, default=40)
    p.add_argument("--fixed-starts", type=int, default=20)
    p.add_argument("--seed", type=int, default=712081)
    p.add_argument("--output", type=Path, required=True)
    scan(p.parse_args())
