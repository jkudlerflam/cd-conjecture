"""Follow the four-cosine branch with the physical n=5 WR1 readout.

Continuation uses binary64 with row-wise Jacobian equilibration. Tables,
calibration and endpoint polishing use decimal arithmetic at 76 digits.
Any candidate still needs independent root and resonance certification.
"""

import argparse
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import time

import numpy as np

TEAM_A = Path(__file__).resolve().parents[3] / "d7_larger_n_20261129"
sys.path.insert(0, str(TEAM_A / "audit"))
from algebraic_n5 import cubic_clock
from physical import carrier_hopping, clock_controls, inverse

getcontext().prec = 76
N = 5
ONE = D(1)
ZERO = D(0)
NAMES = ["mu", "eta", "Re kappaL", "Re kappaR", "zeta"]


def dec(value):
    return D(value.numerator) / D(value.denominator)


def solve_decimal(a, b):
    """Pivoted elimination for the five-by-five polishing problem."""
    matrix = [list(row) + [v] for row, v in zip(a, b)]
    for j in range(len(b)):
        p = max(range(j, len(b)), key=lambda i: abs(matrix[i][j]))
        if not matrix[p][j]:
            raise ArithmeticError("singular polishing Jacobian")
        matrix[j], matrix[p] = matrix[p], matrix[j]
        matrix[j] = [v / matrix[j][j] for v in matrix[j]]
        for i in range(len(b)):
            if i != j and matrix[i][j]:
                q = matrix[i][j]
                matrix[i] = [v-q*w for v, w in zip(matrix[i], matrix[j])]
    return [row[-1] for row in matrix]


def harmonic_map(mass):
    physical = carrier_hopping(N, Q(mass))
    scale = dec(max(abs(q) for row in physical for q in row))
    t = [[dec(v)/scale for v in row] for row in physical]
    weights, _, weight_error = cubic_clock(280)
    p, ll, rr = clock_controls(weights)
    basis = [[[Q(0) for _ in range(N)] for _ in range(N)] for _ in NAMES]
    for i in range(N):
        basis[0][i][i], basis[1][i][i], basis[4][i][i] = Q(1), p[i], weights[i]
        if i+1 < N:
            basis[2][i][i+1] = basis[2][i+1][i] = ll[i]
            basis[3][i][i+1] = basis[3][i+1][i] = rr[i]

    # Expand the Laurent determinant by assigning one new column per row.
    # Base six packs the five exponents, since total control degree is <=5.
    units = [6**j for j in range(5)]
    stage = {0: {(0, 0): ONE}}
    for i in range(N):
        following = {}
        for mask, poly in stage.items():
            for j in range(N):
                if mask >> j & 1:
                    continue
                sign = (-1)**((mask >> (j+1)).bit_count())
                entries = [(1, 0, sign*t[i][j]), (-1, 0, sign*t[j][i])]
                entries.extend((0, unit, sign*dec(mat[i][j]))
                               for unit, mat in zip(units, basis) if mat[i][j])
                out = following.setdefault(mask | 1 << j, defaultdict(D))
                for dq, dp, coeff in entries:
                    for (q, power), val in poly.items():
                        out[q+dq, power+dp] += coeff*val
        stage = following
    full = stage[(1 << N)-1]
    select = sorted({p for (q, p) in full if q >= 0})
    powers = np.array([[(p // u) % 6 for u in units] for p in select])
    rows = [[full.get((q, p), ZERO) for p in select] for q in range(N)]
    lead = full[(N, 0)]

    # Exact carrier inverse checks the fifth-cosine trace row independently.
    inv = inverse(physical)
    trace = [dec(sum(inv[i][j]*v[j][i] for i in range(N) for j in range(N)))*scale for v in basis]
    terr = max(abs(rows[4][select.index(u)]/lead - v) for u, v in zip(units, trace))
    symerr = max(abs(a-full.get((-q, p), ZERO)) for (q, p), a in full.items())
    assert terr < D("1e-52") and symerr < D("1e-65")
    # P(theta)=F0+2∑F_j cos(j theta); imposing F3−F5 gives T4 factor.
    rows[3][select.index(0)] -= lead
    return dict(scale=scale, lead=lead, powers=powers, rows=rows, trace=trace,
                diagnostics=dict(clock_weight_error_upper=str(dec(weight_error)),
                                 carrier_scale_max_abs=str(scale), F5_normalized=str(lead),
                                 trace_row_max_error=str(terr), reciprocity_error=str(symerr),
                                 trace_row_normalized=list(map(str, trace))))


class Model:
    def __init__(self, mass):
        raw = harmonic_map(mass)
        self.mass = mass
        self.scale = raw["scale"]
        self.lead = raw["lead"]
        self.powers = raw["powers"]
        self.info = raw["diagnostics"]
        self.exact = raw["rows"]
        self.rows = np.array(self.exact, dtype=float)
        self.grad = np.zeros((5, 5, len(self.powers)))
        where = {tuple(p): i for i, p in enumerate(self.powers)}
        for index, p in enumerate(self.powers):
            for j in np.flatnonzero(p):
                reduced = p.copy()
                reduced[j] -= 1
                self.grad[:, j, where[tuple(reduced)]] += p[j]*self.rows[:, index]
        self.trace = np.array(raw["trace"], dtype=float)
        self.sparse = [[(v, tuple((j, int(k)) for j, k in enumerate(p) if k))
                        for v, p in zip(row, self.powers) if v] for row in self.exact]

    def fj(self, x):
        powers = np.array([x**k for k in range(6)]).T
        mon = np.prod(powers[np.arange(5), self.powers], axis=1)
        return self.rows @ mon, self.grad @ mon

    def hp(self, x):
        powers = [[ONE]+[v**k for k in range(1, 6)] for v in x]
        values, jacobian = [], []
        for row in self.sparse:
            f, jac = ZERO, [ZERO]*5
            for weight, mon in row:
                term = weight
                for j, power in mon:
                    term *= powers[j][power]
                f += term
                for j, degree in mon:
                    term = weight*degree
                    for k, power in mon:
                        term *= powers[k][power-int(j == k)]
                    jac[j] += term
            values.append(f)
            jacobian.append(jac)
        return values, jacobian

    def polish(self, guess, *, target=None, plane=None):
        # target is fifth cosine. Absent it, fix the supplied hyperplane.
        x = [D(str(v)) for v in guess]
        if plane is not None:
            normal = [D(str(v)) for v in plane]
            offset = sum(v*t for v, t in zip(x, normal))
        for iteration in range(15):
            vals, jac = self.hp(x)
            if target is None:
                vals[-1] = sum(v*t for v, t in zip(x, normal))-offset
                jac[-1] = normal
            else:
                vals[-1] += 2*D(str(target))*self.lead
            update = solve_decimal(jac, [-q for q in vals])
            x = [v+change for v, change in zip(x, update)]
            if max(map(abs, update)) < D("1e-58"):
                break
            if max(map(abs, update)) > 3:
                raise ArithmeticError("polish left initial branch")
        vals, _ = self.hp(x)
        sector_error = max(abs(v/self.lead) for v in vals[:4])
        fifth = -vals[4]/(2*self.lead)
        if sector_error > D("1e-33") or (
                target is not None and abs(fifth-D(str(target))) > D("1e-32")):
            raise ArithmeticError("76-digit correction unresolved")
        physical = [format(self.scale*v, ".58g") for v in x]
        return dict(physical_real=physical, normalized=np.array(x, dtype=float).tolist(),
                    fifth_cosine=str(fifth), first_four_residual_F5=str(sector_error),
                    decimal_newton_steps=iteration+1)


def local_frame(model, x):
    f, full = model.fj(x)
    scale = np.linalg.norm(full[:4], axis=1)
    jac = full[:4]/scale[:, None]
    _, singular, vh = np.linalg.svd(jac, full_matrices=True)
    return f[:4]/scale, jac, vh[-1], singular


def correct(model, predict, tangent):
    x = predict.copy()
    for iteration in range(12):
        f, jac, _, _ = local_frame(model, x)
        rhs = np.r_[f, np.dot(x-predict, tangent)]
        mat = np.vstack((jac, tangent))
        change = np.linalg.solve(mat, -rhs)
        x += change
        if np.linalg.norm(change) < 4e-10*(1+np.linalg.norm(x)):
            return x, iteration+1
        if np.linalg.norm(x-predict) > 1.5:
            break
    raise ArithmeticError("predictor correction failed")


def follow(model, seed, sign, steps):
    x = np.array(seed["normalized"])
    _, _, tangent, singular = local_frame(model, x)
    if tangent[-1] < 0:
        tangent = -tangent
    tangent *= sign
    step = .035
    fifth = float(seed["fifth_cosine"])
    best = (abs(fifth), x.copy(), tangent.copy())
    zrange = [0., 0.]
    frange = [fifth, fifth]
    smin = singular[-1]
    old_points = []
    targets = []
    visited = set()
    rejects = calls = advanced = 0
    status = "step cap"
    for turn in range(steps):
        if step < 2e-7:
            status = "minimum step"
            break
        pred = x+step*tangent
        try:
            nx, count = correct(model, pred, tangent)
            calls += count
            _, _, nt, sv = local_frame(model, nx)
            align = np.dot(tangent, nt)
            if align < 0:
                nt, align = -nt, -align
            if align < .75 or np.linalg.norm(nx-pred) > .35*step:
                raise ArithmeticError("excess bend")
        except (ArithmeticError, np.linalg.LinAlgError):
            rejects += 1
            step *= .4
            continue
        nf = -.5*model.trace@nx
        advanced += 1
        for goal in (0., .63, -.63):
            if goal in visited or (nf-goal)*(fifth-goal) > 0 or nf == fifth:
                continue
            guess = x+(nx-x)*(goal-fifth)/(nf-fifth)
            try:
                target = model.polish(guess, target=goal)
                targets.append(dict(target_cosine=goal, **target))
                visited.add(goal)
            except ArithmeticError:
                pass
        if abs(nf) < best[0]:
            best = (abs(nf), nx.copy(), nt.copy())
        zeta = float(model.scale)*nx[-1]
        zrange, frange = [min(zrange[0], zeta), max(zrange[1], zeta)], [min(frange[0], nf), max(frange[1], nf)]
        smin = min(smin, sv[-1])
        step = min(.22, step*(1.30 if align > .97 and count <= 5 else 1.02))
        x, tangent, fifth = nx, nt, nf
        if targets:
            status = "resolved ten-root target"
            break
        if np.max(abs(x)) > 60:
            status = "normalized control cap"
            break
        if len(old_points) > 8 and min(np.linalg.norm(x-q) for q in old_points[:-6]) < .35*step:
            status = "near a previously followed point"
            break
        if turn % 5 == 0:
            old_points.append(x.copy())
    polished = model.polish(best[1], plane=best[2])
    return dict(direction=sign, status=status, accepted=advanced, rejected=rejects,
                successful_newton_iterations=calls, smallest_equilibrated_jacobian_sv=float(smin),
                physical_zeta_range=zrange, sampled_fifth_cosine_range=frange,
                best_hp=polished, targets=targets)


def seeds(mode):
    anchors = json.loads((TEAM_A/"continuation/anchors5.json").read_text())["by_mass"]
    eight = json.loads((TEAM_A/"audit/input_n5_eight.json").read_text())
    named = [eight["mu"], eight["eta"], eight["kappaL"][0], eight["kappaR"][0]]
    assert named == anchors["2"][2]
    ordered = {"2": [named]+anchors["2"][:2]}
    if mode == "production":
        ordered["1.89"] = anchors["1.89"]
        path = TEAM_A/"data/uc29-a-partial5-1431/results/partial5.json"
        partial = json.loads(path.read_text())["masses"]["2.1"]["branches"]
        ordered["2.1"] = [list(map(str, x["real_controls"])) for x in partial]
    else:
        ordered["2"] = [named]
    return ordered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["smoke", "production"], required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    steps = 2 if args.mode == "smoke" else 210
    start = time.monotonic()
    report = dict(mode=args.mode, control_order=NAMES,
                  scope="real reciprocal coefficient with one WR1 projector; tau units",
                  continuation_dtype="binary64", hp_digits=getcontext().prec,
                  step_attempt_cap=steps, masses={})
    for mass, anchors in seeds(args.mode).items():
        model = Model(mass)
        records = []
        report["masses"][mass] = dict(model=model.info, routes=records)
        for index, row in enumerate(anchors):
            x = [D(str(v))/model.scale for v in row]+[ZERO]
            seed = model.polish(x, plane=[0, 0, 0, 0, 1])
            directions = (1,) if args.mode == "smoke" else (1, -1)
            for sign in directions:
                result = follow(model, seed, sign, steps)
                records.append(dict(anchor=index, original_tau=row,
                                    origin_fifth_cosine=seed["fifth_cosine"], **result))
                report["elapsed_seconds"] = time.monotonic()-start
                args.output.write_text(json.dumps(report, indent=2)+"\n")
                print(mass, index, sign, result["status"], "steps", result["accepted"],
                      "closest", result["best_hp"]["fifth_cosine"][:20],
                      "hits", len(result["targets"]), flush=True)


if __name__ == "__main__":
    main()
