"""Validated integration of the real, dimensionless opposite-chirality ODE.

All flow enclosures use integer endpoints on the mesh 2^-100. Input velocity
and vertex bounds are decimal rationals. The log time here is 10^11 g^2 ell.
"""
import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path


UNIT = 1 << 100


def ceil_div(a, b):
    return -((-a) // b)


@dataclass(frozen=True, slots=True)
class Box:
    lo: int
    hi: int

    @classmethod
    def of(cls, low, high):
        assert low <= high
        return cls((low * UNIT).__floor__(), (high * UNIT).__ceil__())

    def __add__(self, y):
        return Box(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return Box(self.lo - y.hi, self.hi - y.lo)

    def __mul__(self, y):
        products = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Box(min(products) // UNIT, ceil_div(max(products), UNIT))

    def divided_by(self, n):
        assert n > 0
        return Box(self.lo // n, ceil_div(self.hi, n))

    def reciprocal(self):
        assert self.lo > 0
        return Box(UNIT**2 // self.hi, ceil_div(UNIT**2, self.lo))

    def sqrt(self):
        assert self.lo >= 0
        return Box(isqrt(UNIT * self.lo), isqrt(UNIT * self.hi) + 1)

    def expand(self, radius):
        return Box(self.lo - radius, self.hi + radius)

    def report(self):
        # Outward rounding in units of 10^-11, including negative endpoints.
        den = 10**11
        return [str(Q(self.lo*den // UNIT, den)), str(Q(ceil_div(self.hi*den, UNIT), den))]


ZERO = Box(0, 0)


def pi_box():
    def atan_bounds(base, terms):
        s = sum(Q((-1)**j, (2*j+1)*base**(2*j+1)) for j in range(terms))
        t = s + Q((-1)**terms, (2*terms+1)*base**(2*terms+1))
        return min(s, t), max(s, t)
    a, b = atan_bounds(5, 32), atan_bounds(239, 10)
    return Box.of(16*a[0] - 4*b[1], 16*a[1] - 4*b[0])


def read_inputs(table):
    def scaled(endpoints, factor):
        low, high = map(Q, endpoints)
        return Box.of(low * factor, high * factor)
    v = [scaled(channel["v_over_t0"], 10**16) for channel in table["channels"]]
    n = len(v)
    assert n == 5 and table["right_sign"] == [-1, 1, -1, 1, -1]
    pi = pi_box()
    edges = list(combinations(range(n), 2))
    coeff = table["enclosures_decimal"]
    diag = []
    for i, vi in enumerate(v):
        f = scaled(coeff["F_RL"][i][i], 10**5)
        diag.append(f * (pi * (vi + vi)).reciprocal())
    forward, pairs, rho = [], [], []
    for i, j in edges:
        vsum = v[i] + v[j]
        prod = v[i] * v[j]
        f = scaled(coeff["F_RL"][i][j], 10**5)
        c = scaled(coeff["C_RL"][i][j], 10**5)
        forward.append(f * (pi * vsum).reciprocal())
        root = prod.sqrt()
        pairs.append(c * (pi * (root + root)).reciprocal())
        rho.append((prod + prod + prod + prod) * (vsum * vsum).reciprocal())
    return IntervalFlow(n, edges, rho), diag + forward + pairs


class IntervalFlow:
    def __init__(self, n, edges, rho):
        self.n, self.edges, self.rho = n, edges, rho
        self.offset = n + len(edges)
        index = {edge: self.offset + e for e, edge in enumerate(edges)}
        self.triangles = [(index[i, j], index[j, k], index[i, k])
                          for i, j, k in combinations(range(n), 3)]

    def bilinear(self, a, b):
        """B(a,b), where beta(x)=B(x,x); B need not be symmetric."""
        out = [ZERO] * len(a)
        for e, (i, j) in enumerate(self.edges):
            f, p = self.n + e, self.offset + e
            pp = a[p] * b[p]
            out[i] = out[i] - pp
            out[j] = out[j] - pp
            out[f] = self.rho[e] * pp
            out[p] = (a[f] + a[f] - a[i] - a[j]) * b[p]
        for i, j, k in self.triangles:
            out[i] = out[i] - a[j] * b[k]
            out[j] = out[j] - a[k] * b[i]
            out[k] = out[k] - a[i] * b[j]
        return out

    def jet(self, state, order):
        # a_k = y^(k)/k!. The convolution uses every ordered split.
        coeff = [state]
        for m in range(order):
            terms = [self.bilinear(coeff[j], coeff[m-j]) for j in range(m+1)]
            coeff.append([sum(row, ZERO).divided_by(m+1) for row in zip(*terms)])
        return coeff

    def step(self, state, den, order):
        def size(boxes):
            return max(max(-b.lo, b.hi) for b in boxes)
        # A strict Picard tube encloses the trajectory on [0,1/den].
        radius = max(1, ceil_div(2*size(self.bilinear(state, state)), den))
        for _ in range(8):
            tube = [x.expand(radius) for x in state]
            if size(self.bilinear(tube, tube)) < den * radius:
                break
            radius *= 2
        else:
            raise ArithmeticError("Step too large for a Picard tube.")
        start = self.jet(state, order-1)
        tail = self.jet(tube, order)[-1]
        coeff = start + [tail]
        return [sum((a.divided_by(den**k) for k, a in enumerate(row)), ZERO)
                for row in zip(*coeff)]

    def report(self, state):
        norm2 = sum((x*x for x in state[:self.n]), ZERO).divided_by(2)
        u = ZERO
        for e, (i, j) in enumerate(self.edges):
            f, p = state[self.n + e], state[self.offset + e]
            pp = p * p
            u = u + ((f + f - state[i] - state[j]) * pp).divided_by(2)
            norm2 = norm2 + f * f * self.rho[e].reciprocal() + pp
        for i, j, k in self.triangles:
            u = u - state[i] * state[j] * state[k]
        report = dict(U=u.report(), metric_norm_squared=norm2.report(),
                      maximum_state_interval_width=str(Q(max(x.hi-x.lo for x in state), UNIT)))
        if u.lo > 0:
            # Exact outward upper bound for ||x||^2/(3 U) in these units.
            scale = 10**15
            bound = Q(ceil_div(norm2.hi * scale, 3*u.lo), scale)
            report["additional_lifetime_at_most"] = str(bound)
        e24 = self.edges.index((1, 3))
        p = state[self.offset + e24]
        if p.lo <= 0:
            return report
        normalized = [x * p.reciprocal() for x in state]
        a, b = ZERO - normalized[1], ZERO - normalized[3]
        c = normalized[self.n + e24]
        sub_pairs = [x for k, x in enumerate(normalized[self.offset:]) if k != e24]
        sub_density = [x for k, x in enumerate(normalized[:self.offset])
                       if k not in (1, 3, self.n + e24)]
        pair_size = max(max(-x.lo, x.hi) for x in sub_pairs)
        density_size = max(max(-x.lo, x.hi) for x in sub_density)
        entered = (all(45*UNIT <= 100*x.lo <= 100*x.hi <= 55*UNIT for x in (a, b, c))
                   and 20*pair_size <= UNIT and 40*density_size <= UNIT)
        assert 99*UNIT < 100*self.rho[e24].lo <= 100*self.rho[e24].hi < 100*UNIT
        report["P24_cone"] = dict(entered=entered, P24=p.report(), a=a.report(),
                                   b=b.report(), c=c.report(), rho24=self.rho[e24].report(),
                                   other_P_ratio_absolute_upper=str(Q(pair_size, UNIT)),
                                   other_F_ratio_absolute_upper=str(Q(density_size, UNIT)))
        return report


def validate(table, den, order, checkpoints):
    flow, state = read_inputs(table)
    assert den > 0 and den & (den-1) == 0
    assert order >= 2
    time = Q(0)
    records = {str(time): flow.report(state)}
    step_counts = {}
    for end in checkpoints:
        assert end > time and end.denominator & (end.denominator-1) == 0
        while time < end:
            den_step = den
            max_coordinate = max(max(-x.lo, x.hi) for x in state)
            while 128*max_coordinate > den_step*UNIT or Q(1, den_step) > end-time:
                den_step *= 2
            state = flow.step(state, den_step, order)
            time += Q(1, den_step)
            step_counts[den_step] = 1 + step_counts.get(den_step, 0)
        row = flow.report(state)
        if "additional_lifetime_at_most" in row:
            row["pole_time_at_most"] = str(time + Q(row["additional_lifetime_at_most"]))
        records[str(time)] = row
    assert any("pole_time_at_most" in row for row in records.values())
    assert any(row["P24_cone"]["entered"] for row in records.values())
    return dict(scale="s=10^11 g^2 log(Lambda/E)", interval_grid=str(Q(1, UNIT)),
                maximum_step=str(Q(1, den)), steps_by_denominator=step_counts,
                taylor_order=order, records=records)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path)
    ap.add_argument("--den", type=int, default=512, help="smallest dyadic step denominator")
    ap.add_argument("--order", type=int, default=6)
    ap.add_argument("--until", nargs="+", type=Q,
                    default=list(map(Q, ["1/4", "1/2", "19/32", "79/128", "635/1024",
                                         "325151/524288", "1300605/2097152",
                                         "10404841/16777216"])))
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    raw = args.input.read_bytes()
    result = validate(json.loads(raw), args.den, args.order, args.until)
    result["input_sha256"] = sha256(raw).hexdigest()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["records"], indent=2))
