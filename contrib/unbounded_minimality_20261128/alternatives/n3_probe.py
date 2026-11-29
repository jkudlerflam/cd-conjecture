"""Bounded n=3 symbol probe; no many-body calculations or CFT inference."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib
import json
import math
import random
import time
from seven_state_checks import solve


def exact_t(n=3):
    states = list(product(range(n+1), repeat=2))
    a = [[F(4 if p == q else -int((p[0] == q[0] and abs(p[1]-q[1]) == 1)
                                  or (p[1] == q[1] and abs(p[0]-q[0]) == 1)))
          for q in states] for p in states]
    x = solve(a, [F(p == (n, 0)) for p in states])
    us = [[value*F(p[0] == j) for p, value in zip(states, x)] for j in range(n)]
    vs = [[value*F(p[1] == j) for p, value in zip(states, x)] for j in range(n)]
    rv = [solve(a, v) for v in vs]
    return [[-2*sum(a*b for a, b in zip(u, v)) for v in rv] for u in us]


def bare_grid(t, grid=256):
    out = []
    for j in range(grid):
        k = -math.pi+2*math.pi*j/grid
        z = complex(math.cos(k), math.sin(k))
        h = [[t[a][b]*z+t[b][a]*z.conjugate() for b in range(3)] for a in range(3)]
        out.append((k, h[0][0].real, h[1][1].real, h[2][2].real,
                    h[0][1], h[1][2], h[0][2]))
    return out


def determinants(grid, p):
    mu, z, ar, ai, br, bi = p
    for k, d0, d1, d2, h01, h12, h02 in grid:
        d0 += mu+z
        d1 += mu
        d2 += mu-z
        h01 += complex(ar, ai)
        h12 += complex(br, bi)
        yield (k, d0*d1*d2-d0*abs(h12)**2-d1*abs(h02)**2-d2*abs(h01)**2
               +2*(h01*h12*h02.conjugate()).real)


def root_brackets(grid, p):
    vals = list(determinants(grid, p))
    vals.append((vals[0][0]+2*math.pi, vals[0][1]))
    return [[a[0], b[0]] for a, b in zip(vals, vals[1:]) if a[1]*b[1] < 0]


def main():
    started = time.monotonic()
    t = exact_t()
    grid = bare_grid([[float(x) for x in row] for row in t])
    rng = random.Random(20261128)
    best = None
    histogram = {}
    for trial in range(4000):
        # First half: the matched complex swap. Second half: independent swaps.
        matched = trial < 2000
        mu = rng.randrange(-400, 401)/10000
        z = rng.randrange(-300, 301)/10000
        ar = rng.randrange(-250, 251)/10000
        ai = rng.randrange(-50, 51)/10000
        br = ar if matched else rng.randrange(-250, 251)/10000
        bi = ai if matched else rng.randrange(-50, 51)/10000
        p = [mu, z, ar, ai, br, bi]
        brackets = root_brackets(grid, p)
        key = ("matched" if matched else "independent")+"_"+str(len(brackets))
        histogram[key] = histogram.get(key, 0)+1
        if best is None or len(brackets) > len(best["brackets"]):
            best = dict(trial=trial, matched=matched, parameters=p, brackets=brackets)
        if len(brackets) >= 6:
            break
    result = dict(exact_T=[[str(x) for x in row] for row in t],
                  attempted=trial+1, deterministic_seed=20261128, histogram=histogram,
                  best=best, elapsed_seconds=time.monotonic()-started,
                  scope="Finite leading symbol only; a failed bounded scan is not a no-go",
                  superseded_by="inputs/team_a_n3_snapshot.json contains an accessible six-root certificate",
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    Path(__file__).with_name("n3_probe.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
