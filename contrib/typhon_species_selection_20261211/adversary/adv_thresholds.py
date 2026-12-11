"""Adversary: independent threshold analysis from the stored per-content energies (pure Python, no import of
pr8_big.py / heis_pr8.py / analyze_results.py).

For a spread direction u (eps = D*u, u in [0,1]^n, max u - min u = 1) the ground content at D minimises
E(p) + sum(sorted_desc(p) * sorted_asc(eps))  (rearrangement; E depends only on the multiset p).
Threshold D*(u) = inf{D > 0 : some depleted content is (weakly) at or below every full content}.
Computed exactly: f(D)=min_full, g(D)=min_depleted are concave piecewise linear; we locate every sign change of
f - g on a fine grid (re-entrance check) and refine each by bisection.
Directions: lin, one raised, one lowered, k raised (k=1..n-1), word-label spreads (n = 4, 8), and random.
Usage: python3 adv_thresholds.py [--rand K]
"""
import json, glob, os, sys, random, math

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
RUNS = os.path.join(ROOT, 'runs/typhon')
OLD = os.path.join(ROOT, 'contrib/d4_nn_unbounded_20261211/overlap_r6/manybody/data/heis_pr8.jsonl')


def load():
    data = {}
    for line in open(OLD):
        r = json.loads(line)
        data.setdefault((r['n'], r['N']), {})['ref'] = {tuple(map(int, k.split(','))): v for k, v in r['E'].items()}
    for fn in sorted(glob.glob(os.path.join(RUNS, 'chiral-species-*-2026*/results/energies_*.jsonl'))):
        if 'resumetest' in fn: continue
        tag = 'smoke' if 'smoke' in fn else 'prod'
        for line in open(fn):
            r = json.loads(line)
            if 'content' in r:
                data.setdefault((r['n'], r['N']), {}).setdefault(tag, {})[tuple(r['content'])] = r['E']
    out = {}
    for k, d in data.items():
        for t in ('prod', 'smoke', 'ref'):
            if t in d: out[k] = d[t]; break
    return out


def nparts(N, n, mx=None):
    if mx is None: mx = N
    if n == 0:
        if N == 0: yield ()
        return
    for a in range(min(N, mx), -1, -1):
        if a * n < N: break
        for r in nparts(N - a, n - 1, a): yield (a,) + r


def make_fg(E, u):
    us = sorted(u)
    full, dep = [], []
    for p, e in E.items():
        slope = sum(a * b for a, b in zip(p, us))   # p sorted descending, us ascending
        (full if min(p) > 0 else dep).append((e, slope))
    def h(D):
        return min(e + D * s for e, s in full) - min(e + D * s for e, s in dep)
    return h


def threshold(E, u, Dmax=40.0, grid=4000):
    h = make_fg(E, u)
    if h(0.0) >= -1e-12: return 0.0, []           # depleted already (weakly) ground at D = 0
    xs = [Dmax * i / grid for i in range(grid + 1)]
    vals = [h(x) for x in xs]
    roots = []
    for i in range(grid):
        if (vals[i] < 0) != (vals[i + 1] < 0):
            lo, hi = xs[i], xs[i + 1]
            for _ in range(80):
                m = (lo + hi) / 2
                if (h(m) < 0) == (vals[i] < 0): lo = m
                else: hi = m
            roots.append(lo)
    return (roots[0] if roots else None), roots


def dirs(n, nrand, rng):
    D = {'lin': [a / (n - 1) for a in range(n)], 'one_up': [0.0] * (n - 1) + [1.0],
         'one_down': [0.0] + [1.0] * (n - 1)}
    for k in range(2, n - 1): D[f'{k}_up'] = [0.0] * (n - k) + [1.0] * k
    if n == 4: D['word_s2'] = [0, 0, 1, 1]                    # k letter changes: 00,11 | 01,10
    if n == 8: D['word_s3'] = [0, 0, .5, .5, .5, .5, 1, 1]  # 000,111 | 4 words k=1 | 010,101
    for i in range(nrand):
        v = [rng.random() for _ in range(n)]; lo, hi = min(v), max(v)
        D[f'rand{i}'] = [(x - lo) / (hi - lo) for x in v]
    return D


if __name__ == '__main__':
    nrand = int(sys.argv[sys.argv.index('--rand') + 1]) if '--rand' in sys.argv else 200
    E_all = load(); rng = random.Random(7)
    res = []
    for (n, N) in sorted(E_all):
        E = E_all[(n, N)]
        if set(E) != set(nparts(N, n)): print('incomplete', n, N); continue
        if n == 2: continue
        row = dict(n=n, N=N)
        reent = {}
        worst = (1e9, None)
        for name, u in dirs(n, nrand, rng).items():
            d, roots = threshold(E, u)
            if not name.startswith('rand'): row[name] = d
            if len(roots) > 1: reent[name] = roots
            if d is not None and d < worst[0]: worst = (d, name)
        row['worst'] = worst[0]; row['worst_dir'] = worst[1] if not worst[1].startswith('rand') else 'random'
        row['reentrant'] = {k: [round(x, 5) for x in v] for k, v in reent.items() if not k.startswith('rand')}
        row['reentrant_random_count'] = sum(1 for k in reent if k.startswith('rand'))
        res.append(row)
        f = lambda x: 'None' if x is None else f'{x * n * n:6.2f}'
        extra = ' '.join(f'{k}={f(row[k])}' for k in row if (k.endswith('_up') and k != 'one_up') or k.startswith('word'))
        print(f"n={n} N={N:2d}  n2*Dc: lin={f(row['lin'])} one_up={f(row['one_up'])} one_down={f(row['one_down'])} "
              f"{extra} | worst(all dirs)={f(row['worst'])} [{row['worst_dir']}]  reentrant={row['reentrant']} "
              f"rand_reent={row['reentrant_random_count']}", flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'adv_thresholds.jsonl'), 'w') as fo:
        for r in res: fo.write(json.dumps(r) + '\n')
