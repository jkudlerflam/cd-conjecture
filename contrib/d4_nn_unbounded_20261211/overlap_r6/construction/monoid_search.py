"""monoid_search.py — exhaustive Krylov (move-graph) search for >= 4 mobile, pairwise-passing, protected labels
in letter-changing NN move structures on 4 letters.  overlap_r6/construction, Claude Opus 5.5 for Sal Pace.

A NN bond h on C^4 with generic nonzero amplitudes inside each "class" of two-site configurations has, on an open
chain of length L, Krylov (product-basis) components = connected components of the graph in which two words are
joined when they differ on one bond by two configurations of the same class.  These are the length-L classes of the
homogeneous quadratic monoid  M = < 0,1,2,3 | ab = cd whenever ab, cd in the same class >.  Signs, phases, fluxes
and diagonal energies do not change components (non-perturbative statement, no energetic truncation).

Structure = rep[16]: rep[p] = smallest two-site configuration in the class of p (p = 4a + b).
Vacuum = letter 0 (WLOG, all letter relabelings are enumerated).

Finite test (necessary conditions for a protected passing label set S, labels = words of length <= 3 padded with 0):
  mobile(w):     [w 0 0] = [0 0 w]                               (length 5)
  nontrivial:    [w] != [0 0 0]                                  (length 3)
  passing(u,v):  [u v 0] = [v u 0]                               (length 7)
  atomic(u):     [u 0^4] != [x y 0] for every pair of mobile nontrivial words x, y (an object may not split)
  protected(S):  the length-7 classes of  0^7,  u 0^4 (u in S),  u v 0 (u <= v in S)  are pairwise distinct
                 (no label vanishes, merges, splits or transfers content between two objects).
Reports the largest S (capped at 6).  T1 (letter-conserving) gives |S| <= 3.

Class C: free vacancy (0x ~ x0, x = 1,2,3) plus ANY set partition of the remaining 13 items (Bell(13) = 27.6M).
Usage: python monoid_search.py C <chunk> <nchunks>
       python monoid_search.py M <m> <chunk> <nchunks>     (exactly m active configs, all classes of size 2)
       python monoid_search.py A <maxactive> <chunk> <nchunks>   (partitions with <= maxactive active configs)
"""
import os, sys, time, json
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import numba as nb
from itertools import combinations


@nb.njit(cache=True)
def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        nx = par[x]; par[x] = r; x = nx
    return r


@nb.njit(cache=True)
def classes(rep, L):
    N = 4 ** L
    par = np.arange(N)
    for x in range(N):
        for i in range(L - 1):
            sh = 4 ** (L - 2 - i)
            p = (x // sh) % 16
            q = rep[p]
            if q != p:
                y = x + (q - p) * sh
                a = _find(par, x); b = _find(par, y)
                if a != b:
                    if a < b:
                        par[b] = a
                    else:
                        par[a] = b
    for x in range(N):
        par[x] = _find(par, x)
    return par


@nb.njit(cache=True)
def evaluate(rep, out_words):
    """Return max |S| (capped at 6); out_words receives one optimal S (padded length-3 words)."""
    R3 = classes(rep, 3)
    R5 = classes(rep, 5)
    cand = np.empty(64, np.int64); nc = 0
    seen = np.full(64, -1, np.int64)
    for w in range(1, 64):
        if R3[w] == R3[0]:
            continue
        if R5[w * 16] != R5[w]:
            continue
        r = R3[w]
        if seen[r] == -1:
            seen[r] = w; cand[nc] = w; nc += 1
    if nc < 4:
        return -nc  # negative: pretest failure, value = number of candidate labels
    R7 = classes(rep, 7)
    emp = R7[0]
    single = np.empty(nc, np.int64)
    pair = np.empty((nc, nc), np.int64)
    comm = np.zeros((nc, nc), np.bool_)
    for i in range(nc):
        single[i] = R7[cand[i] * 256]
    for i in range(nc):
        for j in range(nc):
            pair[i, j] = R7[(cand[i] * 64 + cand[j]) * 4]
    ok = np.ones(nc, np.bool_)
    for i in range(nc):
        for j in range(nc):
            comm[i, j] = pair[i, j] == pair[j, i]
        # self-consistency of a single label
        if single[i] == emp or pair[i, i] == emp or pair[i, i] == single[i]:
            ok[i] = False
        for x in range(nc):
            for y in range(nc):
                if single[i] == pair[x, y]:
                    ok[i] = False  # label splits into two mobile objects: not atomic
        for j in range(nc):
            if j != i and single[j] == single[i]:
                ok[i] = False  # same label after padding: drop both conservatively (dedupe)
    # backtracking for largest S
    best = 0
    stack = np.zeros(6, np.int64)
    vals = np.empty(64, np.int64)
    # iterative DFS
    def_depth = 0
    idx = np.full(7, -1, np.int64)
    depth = 0
    idx[0] = -1
    while True:
        idx[depth] += 1
        if idx[depth] >= nc:
            depth -= 1
            if depth < 0:
                break
            continue
        c = idx[depth]
        if not ok[c]:
            continue
        good = True
        for a in range(depth):
            if not comm[stack[a], c]:
                good = False; break
        if not good:
            continue
        # distinct values: empty, singles, pairs among stack + c
        nv = 0
        vals[nv] = emp; nv += 1
        for a in range(depth):
            vals[nv] = single[stack[a]]; nv += 1
        vals[nv] = single[c]; nv += 1
        for a in range(depth):
            for b in range(a, depth):
                vals[nv] = pair[stack[a], stack[b]]; nv += 1
            vals[nv] = pair[stack[a], c]; nv += 1
        vals[nv] = pair[c, c]; nv += 1
        dup = False
        for a in range(nv):
            for b in range(a + 1, nv):
                if vals[a] == vals[b]:
                    dup = True; break
            if dup:
                break
        if dup:
            continue
        stack[depth] = c
        if depth + 1 > best:
            best = depth + 1
            for a in range(depth + 1):
                out_words[a] = cand[stack[a]]
            if best >= 6:
                return best
        depth += 1
        idx[depth] = c  # next candidates > c
    return best


def rgs_partitions_no_singletons(m):
    """All set partitions of range(m) with no singleton block, as restricted-growth lists."""
    res = []
    def rec(i, a, mx):
        if i == m:
            cnt = np.bincount(a, minlength=mx + 1)
            if (cnt >= 2).all():
                res.append(list(a))
            return
        for b in range(mx + 2):
            a.append(b); rec(i + 1, a, max(mx, b)); a.pop()
    rec(0, [], -1)
    return np.array(res, np.int64).reshape(len(res), m)


def _symmetries():
    """12 symmetries fixing the vacuum letter 0: permutations of {1,2,3} x reflection, as maps on pair index."""
    from itertools import permutations
    S = []
    for p in permutations([1, 2, 3]):
        pi = [0] + list(p)
        for refl in (0, 1):
            m = np.empty(16, np.int64)
            for a in range(4):
                for b in range(4):
                    m[4 * a + b] = 4 * pi[b] + pi[a] if refl else 4 * pi[a] + pi[b]
            S.append(m)
    return np.array(S)


SYM = _symmetries()


@nb.njit(cache=True)
def canonical_part(cls, sym):
    """cls[16] = block id (-1 singleton). True iff this partition is the lexicographically smallest in its orbit,
    compared through the rep[] encoding (rep[p] = min of block)."""
    rep0 = np.empty(16, np.int64)
    _rep_from(cls, rep0)
    img = np.empty(16, np.int64)
    rep1 = np.empty(16, np.int64)
    for s in range(sym.shape[0]):
        for p in range(16):
            img[sym[s, p]] = cls[p]
        _rep_from(img, rep1)
        for p in range(16):
            if rep1[p] < rep0[p]:
                return False
            if rep1[p] > rep0[p]:
                break
    return True


@nb.njit(cache=True)
def _rep_from(cls, rep):
    for p in range(16):
        rep[p] = p
    for p in range(16):
        if cls[p] >= 0:
            for q in range(16):
                if cls[q] == cls[p]:
                    rep[p] = q
                    break


@nb.njit(cache=True)
def scan(subs, parts, chunk, nchunks, sym, hist, hits, hitS):
    nh = 0
    cls = np.empty(16, np.int64)
    rep = np.empty(16, np.int64)
    out = np.zeros(6, np.int64)
    m = subs.shape[1]
    k = -1
    for si in range(subs.shape[0]):
        for pi in range(parts.shape[0]):
            k += 1
            if k % nchunks != chunk:
                continue
            for p in range(16):
                cls[p] = -1
            for t in range(m):
                cls[subs[si, t]] = parts[pi, t]
            if not canonical_part(cls, sym):
                continue
            _rep_from(cls, rep)
            v = evaluate(rep, out)
            hist[v + 64] += 1
            if v >= 4 and nh < hits.shape[0]:
                hits[nh, :] = rep
                hitS[nh, :] = out
                nh += 1
    return nh


def run_M(m, chunk, nchunks):
    """Class M_m: exactly m active configurations, perfect matching (every class has size 2)."""
    t0 = time.time()
    hist = np.zeros(128, np.int64)
    hits = np.zeros((10000, 16), np.int64); hitS = np.zeros((10000, 6), np.int64)
    P = rgs_partitions_no_singletons(m)
    P = np.array([p for p in P if (np.bincount(p) == 2).all()], np.int64)
    subs = np.array(list(combinations(range(16), m)), np.int64)
    nh = scan(subs, P, chunk, nchunks, SYM, hist, hits, hitS)
    allhits = [{'rep': hits[i].tolist(), 'S': hitS[i].tolist()} for i in range(nh)]
    h = {int(i - 64): int(c) for i, c in enumerate(hist) if c}
    with open(f'data_search_M{m}_{chunk}of{nchunks}.json', 'w') as f:
        json.dump({'tag': f'M{m}', 'chunk': chunk, 'nchunks': nchunks, 'hist': h, 'hits': allhits,
                   'sec': time.time() - t0}, f)
    print('M', m, chunk, nchunks, 'hist', h, 'hits', len(allhits), f'{time.time()-t0:.0f}s')


def run_A(maxactive, chunk, nchunks, mmin=2):
    t0 = time.time()
    hist = np.zeros(128, np.int64)
    hits = np.zeros((10000, 16), np.int64); hitS = np.zeros((10000, 6), np.int64)
    allhits = []
    for m in range(mmin, maxactive + 1):
        parts = rgs_partitions_no_singletons(m)
        subs = np.array(list(combinations(range(16), m)), np.int64)
        nh = scan(subs, parts, chunk, nchunks, SYM, hist, hits, hitS)
        allhits += [{'rep': hits[i].tolist(), 'S': hitS[i].tolist()} for i in range(nh)]
        print('m', m, 'done', f'{time.time()-t0:.0f}s', 'hits so far', len(allhits), flush=True)
    h = {int(i - 64): int(c) for i, c in enumerate(hist) if c}
    res = {'tag': f'A{maxactive}', 'chunk': chunk, 'nchunks': nchunks, 'hist': h, 'hits': allhits,
           'sec': time.time() - t0}
    with open(f'data_search_A{maxactive}_{chunk}of{nchunks}.json', 'w') as f:
        json.dump(res, f)
    print('A', maxactive, chunk, nchunks, 'hist', h, 'hits', len(allhits), f'{time.time()-t0:.0f}s')


# ---- class C: free vacancy (0x ~ x0 for x = 1,2,3) + ANY partition of the remaining configurations ----
# items: 0:'00', 1:{01,10}, 2:{02,20}, 3:{03,30}, 4..12: xy with x,y in {1,2,3}
ITEMS = [[0], [1, 4], [2, 8], [3, 12]] + [[4 * a + b] for a in (1, 2, 3) for b in (1, 2, 3)]
ITEM_OF = np.zeros(16, np.int64)
for _i, _it in enumerate(ITEMS):
    for _p in _it:
        ITEM_OF[_p] = _i


@nb.njit(cache=True)
def scan_C(chunk, nchunks, sym, item_of, hist, hits, hitS):
    n = 13
    a = np.zeros(n, np.int64)
    mx = np.zeros(n, np.int64)
    cls = np.empty(16, np.int64)
    cnt = np.zeros(n, np.int64)
    rep = np.empty(16, np.int64)
    out = np.zeros(6, np.int64)
    nh = 0
    k = -1
    # iterate restricted growth strings a[0]=0, a[i] <= max(a[:i]) + 1
    while True:
        k += 1
        if k % nchunks == chunk:
            # block ids for pairs; singleton blocks of items still merge the item's own pairs
            for t in range(n):
                cnt[t] = 0
            for t in range(n):
                cnt[a[t]] += 1
            for p in range(16):
                it = item_of[p]
                b = a[it]
                if p in (1, 4, 2, 8, 3, 12) or cnt[b] >= 2:
                    cls[p] = b
                else:
                    cls[p] = -1
            if canonical_part(cls, sym):
                _rep_from(cls, rep)
                v = evaluate(rep, out)
                hist[v + 64] += 1
                if v >= 4 and nh < hits.shape[0]:
                    hits[nh, :] = rep
                    hitS[nh, :] = out
                    nh += 1
        # next RGS
        i = n - 1
        while i > 0:
            if a[i] <= mx[i - 1]:
                a[i] += 1
                m = mx[i - 1] if mx[i - 1] > a[i] else a[i]
                mx[i] = m
                for t in range(i + 1, n):
                    a[t] = 0
                    mx[t] = m
                break
            i -= 1
        if i == 0:
            break
    return nh


def run_C(chunk, nchunks):
    t0 = time.time()
    hist = np.zeros(128, np.int64)
    hits = np.zeros((100000, 16), np.int64); hitS = np.zeros((100000, 6), np.int64)
    nh = scan_C(chunk, nchunks, SYM, ITEM_OF, hist, hits, hitS)
    allhits = [{'rep': hits[i].tolist(), 'S': hitS[i].tolist()} for i in range(nh)]
    h = {int(i - 64): int(c) for i, c in enumerate(hist) if c}
    res = {'tag': 'C', 'chunk': chunk, 'nchunks': nchunks, 'hist': h, 'hits': allhits, 'sec': time.time() - t0}
    with open(f'data_search_C_{chunk}of{nchunks}.json', 'w') as f:
        json.dump(res, f)
    print('C', chunk, nchunks, 'hist', h, 'hits', len(allhits), f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'A':
        ma, ch, nch = map(int, sys.argv[2:5])
        mmin = int(sys.argv[5]) if len(sys.argv) > 5 else 2
        run_A(ma, ch, nch, mmin)
    elif mode == 'M':
        m, ch, nch = map(int, sys.argv[2:5])
        run_M(m, ch, nch)
    elif mode == 'C':
        ch, nch = map(int, sys.argv[2:4])
        run_C(ch, nch)
