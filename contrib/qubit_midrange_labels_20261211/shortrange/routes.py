"""Saturated-route enumeration for eps^6 label exchange with anchored range-R jets (strict ledger).

Ledger (see SHORTRANGE.md §1): a leg a->b of order k, intermediate b of level j_b refunds 2 j_b.  Under the
loop rule (each leg's own return loop a->b->a must not act on a below a's allowed order o(a); o = 2j for shell
states, o = 6 for P4, 0 for Q) one has k >= j_a + j_b between intermediates and k >= 3 + j for legs touching P4.
The total order then telescopes to >= 6, with equality iff every leg saturates.  This script enumerates all
saturated routes c -> r1 -> ... -> c' (<= NI intermediates) whose legs are anchored pattern jets of range <= R:
window = hull(a ^ b  u  one lowest-level defect of a (if a not in P4)  u  one of b).
Usage: python routes.py q R [NI=3] [NMAX=5]"""
import sys, os, json, itertools, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ordercount'))
from kin import branch, level, defects, exchanges

q = int(sys.argv[1]); R = int(sys.argv[2]); NI = int(sys.argv[3]) if len(sys.argv) > 3 else 3
NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 5
m = 4 if q == 1 else 3
lev, o = branch(m)
t0 = time.time()


def lv(c):
    return level(c, lev) if len(c) > 1 else None


def kleg(ja, jb):
    if ja is None and jb is None:
        return None
    if ja is None:
        return 3 + jb
    if jb is None:
        return 3 + ja
    k = ja + jb
    return k if k >= 1 else None


def anchors(c, j):
    return [(a, b) for (a, b) in defects(c, lev, j)] if j is not None else [None]


def legwin(a, b, ja, jb):
    d = set(a) ^ set(b)
    if not d:
        return None
    best = None
    for A in anchors(a, ja):
        for B in anchors(b, jb):
            W = set(d)
            if A: W |= set(A)
            if B: W |= set(B)
            w = (min(W), max(W))
            if w[1] - w[0] + 1 <= R and (best is None or w[1] - w[0] < best[1] - best[0]):
                best = w
    return best


def neighbours(a, ja, lo, hi, final=False):
    """all b with an anchored saturated leg a->b of range <= R (b intermediate unless final)."""
    out = {}
    A = set(a)
    for x0 in range(lo, hi - R + 2):
        win = set(range(x0, x0 + R))
        rest = A - win
        for p in range(1 << R):
            b = tuple(sorted(rest | {x0 + i for i in range(R) if p >> i & 1}))
            if b == a or len(b) > NMAX or len(b) < 1:
                continue
            jb = lv(b)
            if (jb is None) != final:
                continue
            k = kleg(ja, jb)
            if k is None:
                continue
            w = legwin(a, b, ja, jb)
            if w is None:
                continue
            out[b] = (k, w)
    return out


ex = [e for e in exchanges(m, lev, 12, 2) if (e[1][1] - e[1][0]) % m != (e[1][0] - e[1][1]) % m][:6]
res = dict(q=q, R=R, NI=NI, NMAX=NMAX, pairs=[])
for s, c, cp in ex:
    lo = min(c[0], cp[0]) - 3; hi = max(c[-1], cp[-1]) + 3
    c = tuple(c); cp = tuple(cp)
    cache = {}
    def nb(a):
        if a not in cache:
            cache[a] = neighbours(a, lv(a), lo, hi)
        return cache[a]
    # backward: states b with a final leg b -> cp (legs are symmetric under h.c.: compute from cp side)
    last = {b: v for b, v in neighbours(cp, None, lo, hi).items()}
    routes = []
    frontier = [((c,), [])]
    for depth in range(1, NI + 1):
        new = []
        for path, legs in frontier:
            for b, (k, w) in nb(path[-1]).items():
                if b in path:
                    continue
                p2 = path + (b,); l2 = legs + [(k, w)]
                if b in last:
                    kf, wf = last[b]
                    routes.append(dict(path=[list(x) for x in p2 + (cp,)], levels=[lv(x) for x in p2[1:]],
                                       orders=[kk for kk, _ in l2] + [kf], windows=[list(ww) for _, ww in l2] + [list(wf)]))
                new.append((p2, l2))
        frontier = new if depth < NI else []
        print(' depth', depth, 'frontier', len(frontier), 'routes', len(routes), round(time.time() - t0, 1), flush=True)
    for r in routes:
        r['grading_kept'] = all(((len(b) - len(a)) - k) % 2 == 0 for a, b, k in
                                zip(r['path'], r['path'][1:], r['orders']))
        r['order_total'] = sum(r['orders']) - 2 * sum(r['levels'])
    types = {}
    for r in routes:
        key = str((tuple(r['levels']), tuple(r['orders'])))
        types.setdefault(key, [0, 0]); types[key][0] += 1; types[key][1] += r['grading_kept']
    res['pairs'].append(dict(c=list(c), cp=list(cp), span=s, nroutes=len(routes), types=types, examples=routes[:400]))
    print(q, R, c, cp, 'routes', len(routes), types, flush=True)
res['time_s'] = time.time() - t0
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'routes_q%d_R%d.json' % (q, R)), 'w'))
