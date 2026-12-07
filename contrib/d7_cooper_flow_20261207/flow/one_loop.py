"""Velocity-normalized, spinless opposite-chirality RG for a real vertex.

Only off-diagonal pair transfers are evolved. The repeated pair diagonal is
the intrachannel forward density. Input velocities are in t0 per cell and
vertices per g^2 t0. Time is s = 10^11 g^2 log(Lambda/E).
"""
import argparse
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path


SCALE = 1e11


class Flow:
    def __init__(self, velocities):
        self.n = len(velocities)
        self.edges = list(combinations(range(self.n), 2))
        index = {edge: e for e, edge in enumerate(self.edges)}
        self.triangles = [(index[i, j], index[j, k], index[i, k])
                          for i, j, k in combinations(range(self.n), 3)]
        self.rho = [4 * velocities[i] * velocities[j] / (velocities[i] + velocities[j])**2
                    for i, j in self.edges]

    def split(self, state):
        n = self.n
        edge_end = n + len(self.edges)
        return state[:n], state[n:edge_end], state[edge_end:]

    def beta(self, state):
        diagonal, forward, pairs = self.split(state)
        diagonal_rate = [0.0] * self.n
        forward_rate = []
        pair_rate = []
        for (i, j), fij, pij, rho in zip(self.edges, forward, pairs, self.rho):
            square = pij * pij
            diagonal_rate[i] -= square
            diagonal_rate[j] -= square
            forward_rate.append(rho * square)
            pair_rate.append((2 * fij - diagonal[i] - diagonal[j]) * pij)
        for a, b, c in self.triangles:
            pair_rate[a] -= pairs[b] * pairs[c]
            pair_rate[b] -= pairs[a] * pairs[c]
            pair_rate[c] -= pairs[a] * pairs[b]
        return diagonal_rate + forward_rate + pair_rate

    def invariants(self, state):
        diagonal, forward, _ = self.split(state)
        result = diagonal.copy()
        for (i, j), fij, rho in zip(self.edges, forward, self.rho):
            result[i] += fij / rho
            result[j] += fij / rho
        return result

    def report(self, state):
        diag, forward, pairs = self.split(state)
        gaps = [diag[i] + diag[j] - 2 * fij for (i, j), fij in zip(self.edges, forward)]
        potential = -sum(x * p**2 for x, p in zip(gaps, pairs)) / 2
        potential -= sum(pairs[a] * pairs[b] * pairs[c] for a, b, c in self.triangles)
        norm2 = (sum(x*x for x in diag) / 2
                 + sum(x*x / rho for x, rho in zip(forward, self.rho))
                 + sum(p*p for p in pairs))
        return dict(F_diag=diag, F_edges=forward, P_edges=pairs,
                    delta_minus_two=gaps, U=potential, metric_norm_squared=norm2,
                    potential_lifetime_upper_bound=norm2 / (3 * potential) if potential > 0 else None)


def from_table(table):
    v = table["v"]
    assert all(vi > 0 for vi in v)
    flow = Flow(v)
    f, c = table["F_RL"], table["C_RL"]
    for i in range(flow.n):
        assert math.isclose(f[i][i], c[i][i], rel_tol=1e-9)
    def symmetric_entry(matrix, i, j):
        assert math.isclose(matrix[i][j], matrix[j][i], rel_tol=1e-9, abs_tol=1e-16)
        return (matrix[i][j] + matrix[j][i]) / 2
    diagonal = [f[i][i] / (2 * math.pi * vi * SCALE) for i, vi in enumerate(v)]
    forward = [symmetric_entry(f, i, j) / (math.pi * (v[i] + v[j]) * SCALE)
               for i, j in flow.edges]
    pairs = [symmetric_entry(c, i, j) / (2 * math.pi * math.sqrt(v[i]*v[j]) * SCALE)
             for i, j in flow.edges]
    return flow, diagonal + forward + pairs


def rk4(flow, state, dt):
    k1 = flow.beta(state)
    k2 = flow.beta([y + dt * k / 2 for y, k in zip(state, k1)])
    k3 = flow.beta([y + dt * k / 2 for y, k in zip(state, k2)])
    k4 = flow.beta([y + dt * k for y, k in zip(state, k3)])
    return [y + dt * (a + 2*b + 2*c + d) / 6
            for y, a, b, c, d in zip(state, k1, k2, k3, k4)]


def maxnorm(state):
    return max(map(abs, state))


def integrate(flow, initial, mesh, thresholds, samples):
    state = initial.copy()
    time = 0.0
    landmarks = {}
    observations = {}
    threshold_index = 0
    sample_index = 0
    steps = 0
    while threshold_index < len(thresholds) and time < 5:
        if sample_index < len(samples) and time == samples[sample_index]:
            observations[str(time)] = flow.report(state)
            sample_index += 1
        target = thresholds[threshold_index]
        dt = mesh / max(1, maxnorm(state))
        next_sample = samples[sample_index] if sample_index < len(samples) else math.inf
        dt = min(dt, next_sample - time)
        next_state = rk4(flow, state, dt)
        if maxnorm(next_state) >= target:
            lo, hi = 0.0, dt
            for _ in range(46):
                mid = (lo + hi) / 2
                if maxnorm(rk4(flow, state, mid)) < target:
                    lo = mid
                else:
                    hi = mid
            dt = (lo + hi) / 2
            next_state = rk4(flow, state, dt)
            time += dt
            way = [x/target for x in next_state]
            report = flow.report(way)
            landmarks[str(target)] = dict(time=time, ray_F_diag=report["F_diag"],
                                          ray_F_edges=report["F_edges"], ray_P_edges=report["P_edges"])
            threshold_index += 1
        else:
            time = next_sample if dt == next_sample - time else time + dt
        state = next_state
        steps += 1
    differences = [a-b for a, b in zip(flow.invariants(state), flow.invariants(initial))]
    return dict(mesh=mesh, steps=steps, events=landmarks, samples=observations,
                final_absolute_invariant_error=maxnorm(differences),
                final_scaled_invariant_error=maxnorm(differences)/maxnorm(state))


def algebra_checks():
    single = Flow([1.11])
    assert single.beta([0.37]) == [0.0]
    two = Flow([1.2, 2.1])
    state = [0.1, 0.4, 0.15, -0.21]
    rate = two.beta(state)
    gap = state[0] + state[1] - 2 * state[2]
    gap_rate = rate[0] + rate[1] - 2 * rate[2]
    invariant_rate = 2 * gap * gap_rate - 4 * (1 + two.rho[0]) * state[3] * rate[3]
    assert abs(invariant_rate) < 1e-16
    assert maxnorm(two.invariants(rate)) < 1e-16
    assert maxnorm(two.beta([0.8, -0.2, 0.3, 0.0])) == 0
    return dict(single_channel_beta=0, two_channel_KT_invariant_rate=invariant_rate,
                forward_only_beta=0)


def run(table, meshes):
    flow, initial = from_table(table)
    thresholds = [2, 4, 10, 100, 1000, 10000, 1000000, 100000000]
    samples = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    results = [integrate(flow, initial, mesh, thresholds, samples) for mesh in meshes]
    assert all(len(res["events"]) == len(thresholds) for res in results)
    return dict(scaling="h=1e11*g^2; s=h*log(Lambda/E); state=(Fdiag,Fedges,Poffdiag)/h",
                edges_1based=[[i+1, j+1] for i, j in flow.edges], rho=flow.rho,
                algebra_checks=algebra_checks(),
                convergence=[dict(mesh=r["mesh"], steps=r["steps"],
                                  times={a:b["time"] for a,b in r["events"].items()})
                             for r in results],
                fine=results[-1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="physical vertex table in the documented units")
    parser.add_argument("--meshes", type=float, nargs="+", default=[0.02, 0.01, 0.005])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    data = run(json.loads(raw), args.meshes)
    data["input_sha256"] = sha256(raw).hexdigest()
    args.output.write_text(json.dumps(data, indent=2) + "\n")
    print(json.dumps(data["convergence"], indent=2))
