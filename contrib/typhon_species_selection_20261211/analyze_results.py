"""Pure-Python analysis of the PR8 species-selection runs (no numpy).

Reads every per-content energy file of the Typhon runs plus the old reference data
(overlap_r6/manybody/data/heis_pr8.jsonl), recomputes the thresholds with pr8_big.thresholds, and checks:
  * every energy line's Lanczos/dense residual;
  * SU(n) consistency: E(p) <= E(q) whenever q dominates p (sector p contains every irrep of sector q), so the
    energies must be monotone along the dominance order; this is the nontrivial content of label-permutation
    symmetry once only sorted contents are stored;
  * permutation symmetry directly: pure-Python Lanczos on UNSORTED contents at small N against the stored sorted
    energy (--perm);
  * agreement between overlapping sources (old heis_pr8, smoke, production);
  * at eps = 0: the ground multiplet (contents within 1e-8 of the global minimum) and its dominance-maximal weight
    (= highest weight of the ground SU(n) irrep). Dc = 0 exactly when that highest weight has an empty species.

Usage (repo root):  python3 contrib/typhon_species_selection_20261211/analyze_results.py [--perm]
"""
import os, sys, json, glob, itertools, random, math

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
from pr8_big import thresholds, partitions  # pure-Python parts only

OLD = os.path.join(ROOT, 'contrib/d4_nn_unbounded_20261211/overlap_r6/manybody/data/heis_pr8.jsonl')
RUNS = os.path.join(ROOT, 'runs/typhon')
TOL_DEG = 1e-8


def load():
    src = {}   # (n, N) -> {source: {content: (E, resid)}}
    for line in open(OLD):
        r = json.loads(line)
        src.setdefault((r['n'], r['N']), {})['heis_pr8'] = {
            tuple(map(int, k.split(','))): (v, None) for k, v in r['E'].items()}
    for fn in sorted(glob.glob(os.path.join(RUNS, 'chiral-species-*-2026*/results/energies_*.jsonl'))):
        run = fn.split('/')[-3]
        if 'resumetest' in run: continue
        tag = 'smoke' if 'smoke' in run else 'prod'
        for line in open(fn):
            r = json.loads(line)
            if 'content' not in r: continue
            d = src.setdefault((r['n'], r['N']), {}).setdefault(tag, {})
            d[tuple(r['content'])] = (r['E'], r['resid'])
    return src


def dominates(q, p):
    """q >= p in dominance order (both sorted, same sum)."""
    a = b = 0
    for x, y in zip(q, p):
        a += x; b += y
        if a < b: return False
    return True


def analyse(src):
    rows, problems = [], []
    for (n, N) in sorted(src):
        srcs = src[(n, N)]
        best = 'prod' if 'prod' in srcs else ('smoke' if 'smoke' in srcs else 'heis_pr8')
        need = set(partitions(N, n))
        Ed = srcs[best]
        if set(Ed) != need:
            problems.append(f'n={n} N={N} {best}: {len(need - set(Ed))} contents missing'); continue
        E = {p: Ed[p][0] for p in need}
        res = [Ed[p][1] for p in need if Ed[p][1] is not None]
        maxres = max(res) if res else None
        # cross-source agreement
        xs = {}
        for s, d in srcs.items():
            if s == best: continue
            xs[s] = max(abs(d[p][0] - E[p]) for p in d)
        # dominance monotonicity
        viol = 0.0
        for p in need:
            for q in need:
                if p != q and dominates(q, p): viol = max(viol, E[p] - E[q])
        s = thresholds(n, N, E)
        e0 = min(E.values())
        mult = sorted((p for p in need if E[p] - e0 < TOL_DEG), reverse=True)
        hw = [p for p in mult if not any(q != p and dominates(q, p) for q in mult)]
        full = [p for p in need if min(p) > 0]
        gap_full = min(E[p] for p in full) - e0 if full else None
        rows.append(dict(n=n, N=N, src=best, spp=N / n, comm=(N % n == 0), Dc_lin=s['Dc_lin'], Dc_one=s['Dc_one'],
                         tl=s['takeover_lin'], to=s['takeover_one'], gs0=s['gs0'], maxres=maxres, xs=xs,
                         dom_viol=viol, mult=mult, hw=hw, gap_full=gap_full))
    return rows, problems


# ----------------------------------------------------------------------- pure-Python permutation check
def ground_unsorted(content, iters=200):
    n = len(content); N = sum(content)
    seq = [a for a in range(n) for _ in range(content[a])]
    states = sorted(set(itertools.permutations(seq)))
    idx = {s: i for i, s in enumerate(states)}
    nb = []
    for s in states:
        row = []
        for i in range(N):
            j = (i + 1) % N
            t = list(s); t[i], t[j] = t[j], t[i]; row.append(idx[tuple(t)])
        nb.append(row)
    D = len(states)
    mv = lambda v: [sum(v[k] for k in nb[i]) for i in range(D)]
    rnd = random.Random(1); v = [rnd.random() - 0.5 for _ in range(D)]
    nv = math.sqrt(sum(x * x for x in v)); v = [x / nv for x in v]
    V, al, be = [v], [], []
    for it in range(min(iters, D)):
        w = mv(V[-1]); a = sum(x * y for x, y in zip(w, V[-1])); al.append(a)
        for u in V:   # full reorthogonalisation
            c = sum(x * y for x, y in zip(w, u)); w = [x - c * y for x, y in zip(w, u)]
        b = math.sqrt(sum(x * x for x in w))
        if b < 1e-12: break
        be.append(b); V.append([x / b for x in w])
    m = len(al); offd = be[:m - 1]
    # lowest eigenvalue of tridiagonal by Sturm bisection
    lo = min(al) - 2 * max(offd + [0]) - 1; hi = max(al) + 2 * max(offd + [0]) + 1

    def count(x):
        c = 0; d = 1.0
        for i in range(m):
            d = al[i] - x - (offd[i - 1] ** 2 / d if i > 0 else 0.0)
            if d == 0: d = 1e-300
            if d < 0: c += 1
        return c
    for _ in range(200):
        mid = (lo + hi) / 2
        if count(mid) >= 1: hi = mid
        else: lo = mid
    return (lo + hi) / 2, D


def perm_check(src):
    out = []
    for (n, N, content) in [(3, 6, (1, 2, 3)), (3, 6, (2, 1, 3)), (3, 9, (2, 4, 3)), (4, 8, (1, 3, 2, 2)),
                            (4, 8, (2, 1, 2, 3)), (5, 10, (2, 2, 1, 3, 2)), (6, 8, (1, 2, 1, 1, 2, 1)),
                            (6, 8, (2, 0, 2, 1, 2, 1)), (7, 8, (1, 1, 2, 1, 1, 1, 1))]:
        if (n, N) not in src: continue
        d = src[(n, N)]; s = 'prod' if 'prod' in d else ('smoke' if 'smoke' in d else 'heis_pr8')
        ref = d[s][tuple(sorted(content, reverse=True))][0]
        e, D = ground_unsorted(content)
        out.append((n, N, content, D, e, ref, abs(e - ref)))
        print(f'perm n={n} N={N} {content} dim={D}: E={e:.12f} stored sorted={ref:.12f} diff={abs(e - ref):.1e}',
              flush=True)
    return out


def fmt(x, w=7):
    return 'n/a' if x is None else f'{x:.4f}'


if __name__ == '__main__':
    src = load()
    rows, problems = analyse(src)
    for p in problems: print('PROBLEM', p)
    print('| n | N | N/n | n∣N | Dc_lin | Dc_one | n²Dc_lin | n²Dc_one | takeover lin | takeover one | ground '
          'content(s) at ε=0 | highest weight | max resid | src | Δ vs other src |')
    print('|' + '---|' * 15)
    for r in rows:
        n = r['n']
        k = lambda c: ''.join(map(str, c)) if max(c) < 10 else ','.join(map(str, c))
        mult = ' '.join(k(c) for c in r['mult'])
        xs = ', '.join(f'{s} {v:.0e}' for s, v in r['xs'].items()) or '—'
        print(f"| {n} | {r['N']} | {r['spp']:.2f} | {'yes' if r['comm'] else 'no'} | {fmt(r['Dc_lin'])} | "
              f"{fmt(r['Dc_one'])} | {r['Dc_lin'] * n * n:.2f} | {r['Dc_one'] * n * n:.2f} | {k(r['tl'])} | "
              f"{k(r['to'])} | {mult} | {k(r['hw'][0])} | "
              f"{'—' if r['maxres'] is None else f'{r['maxres']:.1e}'} | {r['src']} | {xs} |")
    print('max dominance violation over all (n,N):', max(r['dom_viol'] for r in rows))
    print('max residual over all energy lines:', max(r['maxres'] for r in rows if r['maxres'] is not None))
    print('max cross-source |dE|:', max([v for r in rows for v in r['xs'].values()] or [0]))
    if '--perm' in sys.argv: perm_check(src)
