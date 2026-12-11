"""Random search + hill climb in the 16-parameter U(1) 'inchworm' family (species.py) for the largest number of
bound, mobile n-clusters (n <= NMAX) whose energy per particle lies within W of the minimum, with larger clusters
(n = NMAX-1, NMAX) strictly above the window (collapse guard).  Bond normalised so the largest single-transfer
amplitude is 1.  Usage: python3 search.py SEED MINUTES [W]  -> search_s{SEED}.json"""
import sys, time, json
import numpy as np
from species import inchworm, species, NPAR

seed = int(sys.argv[1]); minutes = float(sys.argv[2]); W = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
L, NMAX = 12, 6
rng = np.random.default_rng(seed)


def norm(p):
    p = np.array(p, float)
    s = np.max(np.abs(p[:6]))
    return p / s


def evaluate(p):
    o, E, C = species(inchworm(p), L, NMAX)
    es = np.array([r['e'] for r in o])
    estar = es.min()
    if np.argmin(es) + 1 > NMAX - 2 or es[NMAX - 2:].min() < estar + 0.5 * W:
        return -1.0, o
    gaps = sorted(r['e'] - estar for r in o if r['bound'] and r['curv'] > 0.05)
    cnt = sum(g <= W for g in gaps)
    nxt = [g for g in gaps if g > W]
    J = cnt - (min(nxt[0] / W - 1, 1.0) if nxt else 1.0)
    return J, o


def rand():
    return norm(np.concatenate([rng.normal(size=6), rng.uniform(-6, 6, 2), rng.uniform(-3, 3, 6), rng.uniform(-1, 1, 2)]))


t0 = time.time(); best = []
# phase 1: random
while time.time() - t0 < 0.4 * 60 * minutes:
    p = rand(); J, o = evaluate(p)
    best.append((J, p.tolist()))
best.sort(key=lambda x: -x[0]); best = best[:8]
print('random phase best J', [round(b[0], 3) for b in best], flush=True)
results = []
for J0, p0 in best:
    if time.time() - t0 > 60 * minutes:
        break
    p = np.array(p0); J = J0; sig = 0.3
    tl = time.time()
    while time.time() - tl < 0.6 * 60 * minutes / 8:
        q = norm(p + sig * rng.normal(size=NPAR))
        Jq, oq = evaluate(q)
        if Jq >= J:
            p, J = q, Jq
        else:
            sig = max(0.03, sig * 0.98)
    J, o = evaluate(p)
    results.append(dict(J=J, p=p.tolist(), species=[{k: (float(v) if not isinstance(v, (bool, int)) else v) for k, v in r.items()} for r in o]))
    print('climb', round(J0, 3), '->', round(J, 3), flush=True)
json.dump(dict(W=W, L=L, NMAX=NMAX, results=results), open(f'search_s{seed}.json', 'w'), indent=1)
