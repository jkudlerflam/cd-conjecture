"""Search reduced real control families by fitting three reciprocal root pairs.

Each candidate from the floating search is refitted in 256-bit midpoint
arithmetic. A literal rounded input can then be checked with the independent
Cayley certificate. The starting guesses do not exhaust solution branches.
"""
import argparse
from collections import Counter
from decimal import Decimal, localcontext
import json
from pathlib import Path

from flint import arb, arb_mat
import numpy as np
from numpy.polynomial import chebyshev
from scipy.optimize import root

from deletion import OLD, ctx, harmonics
from certify import certify


# A signed integer i means physical coefficient = +/- unknown abs(i)-1.
# The coordinates are always physical uL, uR, Re kappaL, Re kappaR.
MAPS = dict(delete_uL=(0, 1, 2, 3), delete_uR=(1, 0, 2, 3),
            delete_LL=(1, 2, 0, 3), delete_RR=(1, 2, 3, 0),
            tie_fields=(1, 1, 2, 3), opposite_fields=(1, -1, 2, 3))


def restricted(coefficients, mapping):
    tables = [dict() for _ in coefficients]
    for q, row in enumerate(coefficients):
        for powers, value in row.items():
            if any(powers[4:]) or any(d and j == 0 for j, d in zip(mapping, powers)):
                continue
            exp = [0] * 3
            for j, d in zip(mapping, powers[:4]):
                if j:
                    exp[abs(j)-1] += d
                    if j < 0 and d % 2:
                        value = -value
            key = tuple(exp)
            tables[q][key] = tables[q].get(key, 0) + value
    exps = sorted({e for row in tables for e in row})
    return np.array(exps), [[row.get(e, arb(0)) for e in exps] for row in tables]


class ThreeNodes:
    def __init__(self, rows, mapping):
        self.exponent, self.rows = restricted(rows, mapping)
        # On the three zeros of T3, T4=-T2, T5=T7=-T1, and T6=-1.
        self.eq = list(zip(*[(a-2*g, b-f-h, c-e)
                             for a,b,c,d,e,f,g,h in zip(*self.rows)]))
        self.float_rows = np.asarray(self.eq, dtype=float)
        self.float_rows /= np.max(abs(self.float_rows), axis=1)[:, None]
        self.indices = np.arange(3)
        self.deriv = np.asarray([np.maximum(0, self.exponent-u)
                                 for u in np.eye(3, dtype=int)])
        self.last = None

    def floating(self, x):
        if self.last is not None and np.array_equal(self.last, x):
            return self.value, self.jac
        self.last = x.copy()
        powers = np.empty((3, 8))
        powers[:, 0] = 1
        powers[:, 1:] = np.cumprod(np.broadcast_to(x[:, None], (3, 7)), axis=1)
        monos = np.prod(powers[self.indices, self.exponent], axis=-1)
        deriv = self.exponent.T * np.prod(powers[self.indices, self.deriv], axis=-1)
        self.value = self.float_rows @ monos
        self.jac = self.float_rows @ deriv.T
        return self.value, self.jac

    def solve(self, guess):
        with np.errstate(over="ignore", invalid="ignore"):
            res = root(lambda x:self.floating(x)[0], guess, jac=lambda x:self.floating(x)[1],
                       tol=2e-11, options={"maxfev":180})
        x = res.x
        if not np.all(np.isfinite(x)) or max(abs(x)) > 50:
            return None
        f, j = self.floating(x)
        try:
            correction = np.linalg.solve(j, f)
        except np.linalg.LinAlgError:
            return None
        if max(abs(correction)) > 2e-6*(1+max(abs(x))):
            return None
        return x if x[np.argmax(abs(x))] > 0 else -x

    def refit(self, guess):
        x = [arb(str(z)) for z in guess]
        exp = self.exponent.tolist()
        for _ in range(14):
            p = [[v**k for k in range(8)] for v in x]
            def mono(e):
                return p[0][e[0]] * p[1][e[1]] * p[2][e[2]]
            v = [mono(e) for e in exp]
            grad = [[(e[j] * mono([d - int(i == j) for i, d in enumerate(e)])
                      if e[j] else 0) for e in exp] for j in range(3)]
            f = [sum(c*w for c, w in zip(r, v)) for r in self.eq]
            jac = [[sum(c*w for c, w in zip(r, g)) for g in grad] for r in self.eq]
            try:
                step = arb_mat(jac).solve(arb_mat(3, 1, f)).entries()
            except (ValueError, ZeroDivisionError):
                return None
            if any(not w.is_finite() for w in step) or max(abs(float(w)) for w in step) > 1:
                return None
            if max(abs(float(w)) for w in step) < 1e-40:
                coeffs = [sum(c*w for c,w in zip(r,v)) for r in self.rows]
                quotient = [2*coeffs[3]] + [4*z for z in coeffs[4:]]
                scaled = np.asarray([float(q/max(abs(z) for z in quotient)) for q in quotient])
                roots = chebyshev.chebroots(scaled)
                in_unit = [float(z.real) for z in roots if abs(z.imag) < 1e-8 and abs(z.real) < 1]
                return dict(unknowns=[z.mid().str(36, radius=False) for z in x],
                            residual_quartic_real_cosines=[float(z.real) for z in roots if abs(z.imag)<1e-8],
                            residual_cosines_in_open_interval=in_unit,
                            numerical_fermi_points=6+2*len(in_unit))
            x = [(a-b).mid() for a,b in zip(x,step)]
        return None


def literal_point(values, mapping, mass):
    with localcontext() as digits:
        digits.prec = 80
        physical = [Decimal(0) if j == 0 else (1 if j > 0 else -1) * Decimal(values[abs(j)-1])
                    for j in mapping]
        u_l, u_r, left, right = physical
        return dict(n=7, mass=mass, mu=str(u_r), eta=str(u_l-u_r),
                    kappaL=[str(left), "0"], kappaR=[str(right), "0"])


def search(count, seed):
    ctx.prec = 256
    src = json.loads((OLD / "witnesses/five_modes.json").read_text())
    rows = harmonics(src["mass"])
    rng = np.random.default_rng(seed)
    report = dict(mass=src["mass"], random_seed=seed, random_starts_per_map=count,
                  reciprocal_target="zeros of T3(cos k)", families={})
    physical = [float(src["mu"])+float(src["eta"]), float(src["mu"]),
                float(src["kappaL"][0]), float(src["kappaR"][0])]
    for name, mapping in MAPS.items():
        model = ThreeNodes(rows, mapping)
        init = np.array([np.mean([v*np.sign(j) for j,v in zip(mapping, physical) if abs(j)==i])
                         for i in (1,2,3)])
        seeds = list(rng.normal(size=(count, 3)) * 10**rng.uniform(-2, .6, size=(count,1)))
        seeds[:count//4] = init + rng.normal(size=(count//4, 3))*10**rng.uniform(
            -4, 0, size=(count//4, 1))
        found = []
        for guess in [init, *seeds]:
            x = model.solve(guess)
            if x is None or any(max(abs(x-y)) < 2e-5*max(1e-4, max(abs(y))) for y in found):
                continue
            found.append(x)
        rows_out = [r for x in found if (r:=model.refit(x)) is not None]
        hist = Counter(r["numerical_fermi_points"] for r in rows_out)
        for r in rows_out:
            point = literal_point(r["unknowns"], mapping, src["mass"])
            result = certify(point, 72)
            r["rounded_input_certified_points"] = result["real_fermi_points"]
            r["rounded_input_certified_min_speed"] = result["minimum_abs_cell_velocity_lower_bound"]
            if r["rounded_input_certified_points"] != r["numerical_fermi_points"]:
                raise ArithmeticError("root count of rounded input disagrees with the refit")
        report["families"][name] = dict(physical_coordinate_map=mapping,
                                       floating_candidates=len(found), root_counts=dict(hist),
                                       refined=rows_out)
        print(name, len(found), dict(hist), flush=True)
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--starts", type=int, default=256)
    p.add_argument("--seed", type=int, default=761209)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.write_text(json.dumps(search(args.starts, args.seed), indent=2)+"\n")
