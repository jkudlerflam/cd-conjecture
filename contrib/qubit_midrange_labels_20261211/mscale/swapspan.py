"""Per-swap kinematics as a function of m: for every residue difference k (gap = k -> gap = -k mod m),
the minimal span of a residue-conserving move implementing that swap (2- and 3-particle), and the smallest
range R of a two-jet composite through each hierarchy level (ordercount/kin.py's gadget rule).
Final spaces: m=3,4,5,6 from the repo (m=5,6 numerical, HIGHER_ORDER.md); m=7,8 conjectured doubling pattern."""
import sys, os, json, itertools, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../ordercount'))
from kin import branch, level, gadget


def allowed(g, lev):
    return g >= 1 and g not in lev


def swap_moves(m, lev, k, smax, nmax=3):
    """moves c -> cp (c starts at 0) with the same residue multiset whose cyclic-order residue word differs by one
    adjacent transposition of labels differing by +-k. Returns sorted list of (span, c, cp)."""
    out = []
    for n in range(2, nmax + 1):
        for c in itertools.combinations(range(smax), n):
            if c[0] != 0 or level(c, lev) is not None: continue
            w = [x % m for x in c]
            for i in range(n - 1):
                if (w[i + 1] - w[i]) % m not in (k % m, (-k) % m): continue
                w2 = w[:]; w2[i], w2[i + 1] = w2[i + 1], w2[i]
                lo = c[-1] - smax + 1
                for cp in itertools.combinations(range(lo, smax), n):
                    if [x % m for x in cp] != w2 or level(cp, lev) is not None: continue
                    if set(cp) & set(c) == set(c): continue
                    span = max(c[-1], cp[-1]) - min(c[0], cp[0]) + 1
                    if span <= smax: out.append((span, c, cp))
    out.sort()
    return out


if __name__ == '__main__':
    res = {}
    t0 = time.time()
    for m in (3, 4, 5, 6, 7, 8):
        lev, o = branch(m)
        smax = {3: 11, 4: 12, 5: 18, 6: 18, 7: 20, 8: 21}[m]
        nmax = 3 if m <= 5 else 2
        res[m] = dict(o=o, allowed_lt_10=[g for g in range(1, 12) if allowed(g, lev)])
        for k in range(1, m // 2 + 1):
            mv = swap_moves(m, lev, k, smax, nmax)
            two = [x for x in mv if len(x[1]) == 2]
            s = mv[0][0] if mv else None
            ent = dict(span=s, span_two_body=two[0][0] if two else None, example=[list(mv[0][1]), list(mv[0][2])] if mv else None,
                       gmin_contact=min(g for g in range(1, 4 * m + 10) if allowed(g, lev) and g % m == k % m))
            if m <= 6 and two:
                cand = [x for x in two if x[0] <= two[0][0] + 2][:12]
                gj = {}
                for j in range(0, max(lev.values()) + 1):
                    best = None
                    for sp, c, cp in cand:
                        g = gadget(c, cp, lev, j)
                        if g and (best is None or g['R'] < best['R']): best = dict(g, c=list(c), cp=list(cp))
                    gj[j] = dict(entry_order=o // 2 + j, R=best['R'] if best else None, ex=best)
                ent['two_jet'] = gj
                ent['two_jet_minR'] = min(v['R'] for v in gj.values() if v['R'])
            res[m][k] = ent
            print(m, 'o', o, 'k', k, {a: b for a, b in ent.items() if a != 'two_jet'}, round(time.time() - t0, 1), flush=True)
    json.dump(res, open('swapspan.json', 'w'), indent=1, default=str)
