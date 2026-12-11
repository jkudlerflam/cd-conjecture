"""Kinematics and order counting for range-R jets near the period-m branches.

Shell structure of the final constrained space (gap g = distance between consecutive particles):
  level(g) = 0 (blockade, cost eps^0), 1 (cost eps^2), 2 (cost eps^4), ... ; allowed gaps have level None.
  q=1 (m=4): 1->0, 2->1, 3->2, allowed >=4                (o=6)   [proved/numerical, loophole study]
  q=3 (m=3): 1->0, 2->1, 4->2, allowed 3, >=5             (o=6)
  m=5,6   : 1->0, 2->1, {3,4}->2, {5..8}\\{m}->3, allowed m, >=9   (o=8)  [HIGHER_ORDER.md, numerical]
  general m (conjecture): gaps in (2^(j-1), 2^j] \\ {m} at level j, J=ceil(log2 m), o=2J+2.

Outputs (kin.json):
  * s_ex: minimal span of an N_a-conserving move that changes the residue word (2 or 3 particles);
  * s_pass: minimal span of a residue-preserving passing hop;
  * two-jet composite gadgets: for each intermediate level j, the smallest R such that a configuration r of level j
    links c and c' (an exchange pair) with two jets of range R whose windows each contain a level-j defect of r.
"""
import itertools, json, math, sys


def branch(m):
    if m == 4:
        lev = {1: 0, 2: 1, 3: 2}; o = 6
    elif m == 3:
        lev = {1: 0, 2: 1, 4: 2}; o = 6
    else:
        J = math.ceil(math.log2(m)); o = 2 * J + 2
        lev = {1: 0}
        for j in range(1, J + 1):
            for g in range(2 ** (j - 1) + 1, 2 ** j + 1):
                if g != m:
                    lev[g] = j
    return lev, o


def gaps(conf):
    c = sorted(conf)
    return [b - a for a, b in zip(c, c[1:])]


def level(conf, lev):
    """Hierarchy level of a configuration (None = in the final space)."""
    ls = [lev[g] for g in gaps(conf) if g in lev]
    return min(ls) if ls else None


def word(conf, m):
    return tuple(x % m for x in sorted(conf))


def counts(conf, m):
    return tuple(sorted(x % m for x in conf))


def exchanges(m, lev, smax, nmax=3):
    """All (c, c') with c, c' in the final space, same residue multiset, different word, span <= smax.
    c is normalised to start at 0.  Returns list of (span, c, c')."""
    out = []
    for n in range(2, nmax + 1):
        for c in itertools.combinations(range(smax), n):
            if c[0] != 0 or level(c, lev) is not None or c[-1] >= smax:
                continue
            if all(x % m == c[0] % m for x in c):
                continue
            lo = c[-1] - smax + 1
            for cp in itertools.combinations(range(lo, smax), n):
                if level(cp, lev) is not None:
                    continue
                if counts(cp, m) != counts(c, m) or word(cp, m) == word(c, m):
                    continue
                span = max(c[-1], cp[-1]) - min(c[0], cp[0]) + 1
                if span <= smax:
                    out.append((span, c, cp))
    out.sort()
    return out


def passing(m, lev, smax):
    """Residue-preserving single hop x -> x+r (r = 0 mod m) over a particle of another residue."""
    best = None
    for g in range(1, smax):
        if g in lev or g % m == 0:
            continue
        for r in range(m, smax, m):
            if r - g > 0 and (r - g) not in lev:
                span = r + 1
                if best is None or span < best[0]:
                    best = (span, (0, g), (g, r))
    return best


def hull(S):
    return max(S) - min(S) + 1


def defects(r, lev, j):
    """Intervals [a,b] of consecutive particles of r whose gap is at level j."""
    s = sorted(r)
    return [(a, b) for a, b in zip(s, s[1:]) if lev.get(b - a) == j]


def gadget(c, cp, lev, j, pad=3, nmax=4):
    """Smallest max(|W1|,|W2|) over configurations r of level exactly j, W1 = hull(c^r u defect), W2 likewise.
    Also returns whether both windows contain both particles of c resp. c' (two-body controlled legs)."""
    lo = min(min(c), min(cp)) - pad; hi = max(max(c), max(cp)) + pad
    best = None
    for n in range(1, nmax + 1):
        for r in itertools.combinations(range(lo, hi + 1), n):
            if level(r, lev) != j:
                continue
            d1 = set(c) ^ set(r); d2 = set(cp) ^ set(r)
            if not d1 or not d2:
                continue
            ds = defects(r, lev, j)
            for (a1, b1) in ds:
                W1 = d1 | {a1, b1}
                for (a2, b2) in ds:
                    W2 = d2 | {a2, b2}
                    R = max(hull(W1), hull(W2))
                    ctrl = (min(W1) <= min(c) and max(W1) >= max(c) and min(W2) <= min(cp) and max(W2) >= max(cp))
                    key = (R, not ctrl, hull(W1 | W2))
                    if best is None or key < best[0]:
                        best = (key, dict(R=R, r=list(r), W1=[min(W1), max(W1)], W2=[min(W2), max(W2)],
                                          controlled=ctrl, span=hull(W1 | W2)))
    return best[1] if best else None


if __name__ == '__main__':
    res = {}
    for m in (3, 4, 5, 6, 7, 8):
        lev, o = branch(m)
        smax = {3: 11, 4: 12, 5: 15, 6: 17, 7: 22, 8: 22}[m]
        nmax = 3 if m <= 6 else 2
        ex = exchanges(m, lev, smax, nmax)
        s_ex = ex[0][0] if ex else None
        mins = [(c, cp) for s, c, cp in ex if s == s_ex]
        two = [e for e in ex if len(e[1]) == 2]
        pas = passing(m, lev, 4 * m + 8)
        entry = dict(m=m, order_final=o, forbidden={str(g): l for g, l in sorted(lev.items())},
                     s_ex=s_ex, s_ex_two_body=two[0][0] if two else None,
                     minimal_exchanges=[[list(c), list(cp)] for c, cp in mins][:12],
                     s_pass=pas[0] if pas else None, passing_example=pas)
        # composite two-jet gadgets through each level, over all exchange pairs of span <= s_ex+3 (two-body)
        if m <= 6:
            for strict in (False, True):
              cand = [(s, c, cp) for s, c, cp in ex if len(c) == 2 and s <= s_ex + 3
                      and (not strict or (c[1] - c[0]) % m != (c[0] - c[1]) % m)]
              gad = {}
              for j in range(0, max(lev.values()) + 1):
                best = None
                for s, c, cp in cand:
                    g = gadget(c, cp, lev, j)
                    if g and (best is None or (g['R'], not g['controlled']) < (best['R'], not best['controlled'])):
                        best = dict(g, c=list(c), cp=list(cp))
                bestc = None
                for s, c, cp in cand:
                    g = gadget(c, cp, lev, j)
                    if g and g['controlled'] and (bestc is None or g['R'] < bestc['R']):
                        bestc = dict(g, c=list(c), cp=list(cp))
                gad[str(j)] = dict(cost=2 * j, entry_order=o // 2 + j, best=best, best_controlled=bestc)
                print(m, 'strict' if strict else 'all', 'level', j, 'best', best, '\n   controlled', bestc, flush=True)
              entry['two_jet_gadgets' + ('_strict' if strict else '')] = gad
        res[str(m)] = entry
        print(m, 'o', o, 's_ex', s_ex, 'two-body', entry['s_ex_two_body'], 'pass', pas, mins[:4], flush=True)
    json.dump(res, open('kin.json', 'w'), indent=1)
