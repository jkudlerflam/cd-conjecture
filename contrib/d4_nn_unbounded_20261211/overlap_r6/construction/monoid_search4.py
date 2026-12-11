"""monoid_search4.py — same exhaustive Krylov search as monoid_search.py, but labels are padded words of length <= 4
(extended objects: e.g. a one-letter payload between two delimiters, 'x w y 0').  overlap_r6/construction,
Claude Opus 5.5 for Sal Pace, 2026-12-11.

Finite test (necessary conditions, pair level; triple level is checked afterwards by verify_hits.py-style BFS):
  candidate w (length-4 word, 0-padded):  [w] != [0000]  (L = 4);  mobile: [w 0 0] = [0 0 w]  (L = 6);
  labels deduplicated by the L = 6 class of w00;
  single(u) = [u 0^5], pair(u,v) = [u v 0]  (L = 9);  passing: pair(u,v) = pair(v,u);
  atomic: single(u) != pair(x,y) for all candidates x, y;
  protected(S): 0^9, single(u), pair(u,v) (u <= v in S) pairwise distinct.
Usage: python monoid_search4.py A <maxactive> <chunk> <nchunks> [mmin]   |   python monoid_search4.py C <chunk> <nchunks>
"""
import os, sys, time, json
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import numba as nb
from itertools import combinations
from monoid_search import classes, canonical_part, _rep_from, SYM, ITEM_OF, rgs_partitions_no_singletons

MAXC = 256


@nb.njit(cache=True)
def evaluate4(rep, out_words):
    R4 = classes(rep, 4)
    R6 = classes(rep, 6)
    cand = np.empty(MAXC, np.int64); nc = 0
    seen = np.full(4 ** 6, -1, np.int64)
    for w in range(1, 256):
        if R4[w] == R4[0]:
            continue
        if R6[w * 16] != R6[w]:
            continue
        r = R6[w * 16]
        if seen[r] == -1:
            seen[r] = w; cand[nc] = w; nc += 1
    if nc < 4:
        return -nc
    R9 = classes(rep, 9)
    emp = R9[0]
    single = np.empty(nc, np.int64)
    pair = np.empty((nc, nc), np.int64)
    comm = np.zeros((nc, nc), np.bool_)
    for i in range(nc):
        single[i] = R9[cand[i] * 4 ** 5]
    for i in range(nc):
        for j in range(nc):
            pair[i, j] = R9[(cand[i] * 256 + cand[j]) * 4]
    ok = np.ones(nc, np.bool_)
    for i in range(nc):
        for j in range(nc):
            comm[i, j] = pair[i, j] == pair[j, i]
        if single[i] == emp or pair[i, i] == emp or pair[i, i] == single[i]:
            ok[i] = False
        for x in range(nc):
            for y in range(nc):
                if single[i] == pair[x, y]:
                    ok[i] = False
    best = 0
    stack = np.zeros(6, np.int64)
    vals = np.empty(64, np.int64)
    idx = np.full(7, -1, np.int64)
    depth = 0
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
        if depth + 1 >= 6:
            continue
        depth += 1
        idx[depth] = c
    return best


@nb.njit(cache=True)
def scan4(subs, parts, chunk, nchunks, sym, hist, hits, hitS):
    nh = 0
    cls = np.empty(16, np.int64); rep = np.empty(16, np.int64); out = np.zeros(6, np.int64)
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
            for t in range(6):
                out[t] = 0  # reset (stale-entry bug, adversary CS3; verdicts were unaffected)
            v = evaluate4(rep, out)
            hist[v + MAXC] += 1
            if v >= 4 and nh < hits.shape[0]:
                hits[nh, :] = rep; hitS[nh, :] = out; nh += 1
    return nh


@nb.njit(cache=True)
def scan4_C(chunk, nchunks, sym, item_of, hist, hits, hitS):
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
                if p == 1 or p == 4 or p == 2 or p == 8 or p == 3 or p == 12 or cnt[b] >= 2:
                    cls[p] = b
                else:
                    cls[p] = -1
            if canonical_part(cls, sym):
                _rep_from(cls, rep)
                for t in range(6):
                    out[t] = 0
                v = evaluate4(rep, out)
                hist[v + MAXC] += 1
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


def _save(tag, chunk, nchunks, hist, hits, hitS, nh, t0):
    allhits = [{'rep': hits[i].tolist(), 'S': hitS[i].tolist()} for i in range(nh)]
    h = {int(i - MAXC): int(c) for i, c in enumerate(hist) if c}
    with open(f'data_search4_{tag}_{chunk}of{nchunks}.json', 'w') as f:
        json.dump({'tag': tag, 'labels': 'len<=4', 'chunk': chunk, 'nchunks': nchunks, 'hist': h,
                   'hits': allhits, 'sec': time.time() - t0}, f)
    print(tag, chunk, nchunks, 'hist', h, 'hits', len(allhits), f'{time.time()-t0:.0f}s', flush=True)


if __name__ == '__main__':
    t0 = time.time()
    hist = np.zeros(2 * MAXC + 8, np.int64)
    hits = np.zeros((100000, 16), np.int64); hitS = np.zeros((100000, 6), np.int64)
    if sys.argv[1] == 'A':
        ma, ch, nch = map(int, sys.argv[2:5]); mmin = int(sys.argv[5]) if len(sys.argv) > 5 else 2
        nh = 0
        for m in range(mmin, ma + 1):
            parts = rgs_partitions_no_singletons(m)
            subs = np.array(list(combinations(range(16), m)), np.int64)
            k = scan4(subs, parts, ch, nch, SYM, hist, hits[nh:], hitS[nh:]); nh += k
            print('m', m, f'{time.time()-t0:.0f}s', 'hits', nh, flush=True)
        _save(f'A{ma}' + (f'm{mmin}' if mmin > 2 else ''), ch, nch, hist, hits, hitS, nh, t0)
    elif sys.argv[1] == 'C':
        ch, nch = map(int, sys.argv[2:4])
        nh = scan4_C(ch, nch, SYM, ITEM_OF, hist, hits, hitS)
        _save('C', ch, nch, hist, hits, hitS, nh, t0)
