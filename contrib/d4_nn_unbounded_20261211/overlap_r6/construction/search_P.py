"""search_P.py — class P_pi: LETTER-CHANGING free vacancy hop  x 0 <-> 0 pi(x)  (x = 1,2,3; pi a permutation of
{1,2,3}), plus ANY set partition of the remaining 13 items (00 and the 9 configurations xy, x,y in {1,2,3}).
pi = id is class C of monoid_search.py.  pi != id gives sublattice-resolved (staggered) species: a particle x at site
j equals pi(x) at j+1, so species = orbits of (letter, j mod period), and the period-1 abelianised content of two
species can coincide (e.g. pi = (12): '1 on even' and '1 on odd' are different species).  This is the natural place
for labels protected by non-abelian (position-dependent) invariants: targeted search for a counterexample to the
abelian-rank conjecture (adversary CS3).  Symmetry: only the elements of the 12-element group (perms of {1,2,3} x
reflection) that preserve the hop-pair set.  Labels: words of length <= wl (3 or 4), test as monoid_search(4).
Usage: python search_P.py <pi as 3 digits, e.g. 213> <wl> <chunk> <nchunks>
Claude Opus 5.5 for Sal Pace, 2026-12-11."""
import os, sys, time, json
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import numba as nb
from monoid_search import canonical_part, _rep_from, SYM, evaluate
from monoid_search4 import evaluate4


@nb.njit(cache=True)
def scan_P(chunk, nchunks, sym, item_of, forced, wl, hist, hits, hitS):
    n = 13
    a = np.zeros(n, np.int64); mx = np.zeros(n, np.int64)
    cls = np.empty(16, np.int64); cnt = np.zeros(n, np.int64)
    rep = np.empty(16, np.int64); out = np.zeros(6, np.int64)
    nh = 0
    k = -1
    while True:
        k += 1
        if k % nchunks == chunk:
            for t in range(n):
                cnt[t] = 0
            for t in range(n):
                cnt[a[t]] += 1
            for p in range(16):
                b = a[item_of[p]]
                if forced[p] or cnt[b] >= 2:
                    cls[p] = b
                else:
                    cls[p] = -1
            if canonical_part(cls, sym):
                _rep_from(cls, rep)
                for t in range(6):
                    out[t] = 0
                if wl == 3:
                    v = evaluate(rep, out)
                else:
                    v = evaluate4(rep, out)
                hist[v + 256] += 1
                if v >= 4 and nh < hits.shape[0]:
                    hits[nh, :] = rep; hitS[nh, :] = out; nh += 1
        i = n - 1
        while i > 0:
            if a[i] <= mx[i - 1]:
                a[i] += 1
                m = mx[i - 1] if mx[i - 1] > a[i] else a[i]
                mx[i] = m
                for t in range(i + 1, n):
                    a[t] = 0; mx[t] = m
                break
            i -= 1
        if i == 0:
            break
    return nh


def setup(pi):
    pi = [0] + [int(c) for c in pi]
    items = [[0]] + [[4 * x, pi[x]] for x in (1, 2, 3)] + [[4 * a + b] for a in (1, 2, 3) for b in (1, 2, 3)]
    item_of = np.zeros(16, np.int64); forced = np.zeros(16, np.bool_)
    for i, it in enumerate(items):
        for p in it:
            item_of[p] = i
        if len(it) == 2:
            forced[it[0]] = forced[it[1]] = True
    hp = {frozenset(it) for it in items if len(it) == 2}
    keep = [s for s in SYM if {frozenset(int(s[p]) for p in pr) for pr in hp} == hp]
    return item_of, forced, np.array(keep)


if __name__ == '__main__':
    pi, wl, ch, nch = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    item_of, forced, sym = setup(pi)
    t0 = time.time()
    hist = np.zeros(520, np.int64)
    hits = np.zeros((100000, 16), np.int64); hitS = np.zeros((100000, 6), np.int64)
    nh = scan_P(ch, nch, sym, item_of, forced, wl, hist, hits, hitS)
    allhits = [{'rep': hits[i].tolist(), 'S': hitS[i].tolist()} for i in range(nh)]
    h = {int(i - 256): int(c) for i, c in enumerate(hist) if c}
    tag = f'P{pi}w{wl}'
    with open(f'data_searchP_{tag}_{ch}of{nch}.json', 'w') as f:
        json.dump({'tag': tag, 'nsym': len(sym), 'chunk': ch, 'nchunks': nch, 'hist': h, 'hits': allhits,
                   'sec': time.time() - t0}, f)
    print(tag, ch, nch, 'nsym', len(sym), 'hist', h, 'hits', len(allhits), f'{time.time()-t0:.0f}s', flush=True)
