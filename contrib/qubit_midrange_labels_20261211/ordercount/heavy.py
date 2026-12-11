"""Level-0 (blockade-shell) two-jet gadgets with a 'heavy' virtual defect.

A pair of order-3 jets J_a: c -> r, J_b: r -> c' with r outside the blockade space P gives
-J_b D1^-1 J_a at order 6.  Cross terms with the default chain at orders 4, 5 vanish if every
default path from r back to P has order >= 3 (F costs 1; A, A^dag, T cost 2).  Then the jets
are admissible without any fine tuning (orders <= 5 unchanged) [argument in ORDERCOUNT.md].
This script finds, for q=1 and q=3, the smallest R for which such a gadget realises a
two-particle label exchange.  Default distance is computed by Dijkstra on the sites of r inside
each jet window (outside particles can only add adjacencies)."""
import itertools, heapq, json, sys
from kin import branch, exchanges, level, hull


def nbrs(conf):
    s = set(conf)
    lo, hi = min(s) - 2, max(s) + 2
    for j in range(lo, hi + 1):
        occ = j in s
        fac = (j - 1 in s) - (j + 1 in s)
        if fac != 0:                                   # F: create/annihilate at j, cost 1
            yield 1, frozenset(s - {j}) if occ else frozenset(s | {j})
        if occ and j + 1 in s:                          # A^dag, cost 2
            yield 2, frozenset(s - {j, j + 1})
        if not occ and j + 1 not in s:                  # A, cost 2
            yield 2, frozenset(s | {j, j + 1})
        if occ and j + 1 not in s:                      # T, cost 2
            yield 2, frozenset((s - {j}) | {j + 1})
        if not occ and j + 1 in s:
            yield 2, frozenset((s - {j + 1}) | {j})


def inP(conf):
    return all(x + 1 not in conf for x in conf)


def dist(conf, cap=4):
    start = frozenset(conf)
    if inP(start):
        return 0
    seen = {start: 0}; pq = [(0, tuple(sorted(start)))]
    while pq:
        d, cf = heapq.heappop(pq); cf = frozenset(cf)
        if d > seen.get(cf, 99):
            continue
        if inP(cf):
            return d
        if d >= cap:
            continue
        for w, nb in nbrs(cf):
            nd = d + w
            if nd < seen.get(nb, 99) and nd <= cap:
                seen[nb] = nd; heapq.heappush(pq, (nd, tuple(sorted(nb))))
    return cap


def search(m, Rmax, need=3, pad=3, nmax=6, controlled=False):
    lev, o = branch(m)
    ex = [e for e in exchanges(m, lev, 12, 2) if (e[1][1] - e[1][0]) % m != (e[1][0] - e[1][1]) % m]
    best = None
    for s, c, cp in ex[:6]:
        lo = min(c[0], cp[0]) - pad; hi = max(c[-1], cp[-1]) + pad
        for n in range(2, nmax + 1):
            for r in itertools.combinations(range(lo, hi + 1), n):
                if inP(r):
                    continue
                d1 = set(c) ^ set(r); d2 = set(cp) ^ set(r)
                adj = {x for x in r if x + 1 in r or x - 1 in r}
                W1 = d1 | adj; W2 = d2 | adj
                if controlled:
                    W1 = W1 | set(c); W2 = W2 | set(cp)
                R = max(hull(W1), hull(W2))
                if R > Rmax or (best and R > best[0]):
                    continue
                rin1 = [x for x in r if min(W1) <= x <= max(W1)]
                rin2 = [x for x in r if min(W2) <= x <= max(W2)]
                if dist(rin1) < need or dist(rin2) < need:
                    continue
                key = (R, n)
                if best is None or key < best[0:2]:
                    best = (R, n, dict(R=R, c=list(c), cp=list(cp), r=list(r), W1=[min(W1), max(W1)],
                                       W2=[min(W2), max(W2)], d1=dist(rin1), d2=dist(rin2)))
    return best[2] if best else None


if __name__ == '__main__':
    out = {}
    for m in (3, 4):
        for ctl in (False, True):
            out[str(m) + ('_controlled' if ctl else '')] = g = search(m, 9, controlled=ctl)
            print(m, ctl, g, flush=True)
    json.dump(out, open('heavy.json', 'w'), indent=1)
