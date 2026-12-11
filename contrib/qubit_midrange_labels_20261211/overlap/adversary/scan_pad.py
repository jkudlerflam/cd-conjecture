"""Adversary re-scan of NOGO §4 row 1 (R = 3, all 64 number-conserving move graphs), own code, with a free
padding parameter E: the nogo scan uses the tightest box 0^G u 0^G v 0^G (G = R-1 = 2), so passing that needs
more room, or leakage that needs more room, is invisible there.  Here every gap/edge gets G+E zeros.
Criteria otherwise as in NOGO §4: mobile (0^P u 0^{P+1} ~ 0^{P+1} u 0^P), passing (u.v ~ v.u), protected (every
configuration of the component that parses into >= 2 objects separated by >= G zeros parses as {u, v}).
Usage: python3 scan_pad.py MAXLEN E1 [E2 ...]
"""
import sys, itertools, time, json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

R, G = 3, 2
MAXLEN = int(sys.argv[1]); EXTRAS = [int(x) for x in sys.argv[2:]] or [0]
pats = list(range(2 ** R))
edges = [(p, q) for p in pats for q in pats if p < q and bin(p).count('1') == bin(q).count('1')]
words = [w for l in range(1, MAXLEN + 1) for w in (''.join(b) for b in itertools.product('01', repeat=l))
         if w[0] == '1' and w[-1] == '1' and '0' * G not in w]


def toint(s):  # leftmost char = most significant bit
    return int(s, 2)


def parse(s):
    return tuple(sorted(o for o in s.strip('0').split('0' * G) if o)) if '1' in s else ()


def parse_objs(s):
    # split on runs of >= G zeros
    out, cur, z = [], '', 0
    for ch in s:
        if ch == '1':
            if cur and z >= G: out.append(cur.rstrip('0')); cur = ''
            cur += ch; z = 0
        else:
            if cur: cur += ch
            z += 1
    if cur: out.append(cur.rstrip('0'))
    return tuple(sorted(out))


cache = {}


def comps(model, L, N):
    key = (L, N)
    if key in cache: return cache[key]
    st = np.array(sorted(sum(1 << (L - 1 - i) for i in c) for c in itertools.combinations(range(L), N)), dtype=np.int64)
    rows, cols = [], []
    for e in model:
        p, q = edges[e]
        for pos in range(L - R + 1):
            sh = L - R - pos
            win = (st >> sh) & 7
            for a, b in ((p, q), (q, p)):
                sel = np.nonzero(win == a)[0]
                if len(sel):
                    new = st[sel] ^ ((a ^ b) << sh)
                    rows.append(sel); cols.append(np.searchsorted(st, new))
    n = len(st)
    if rows:
        r = np.concatenate(rows); c = np.concatenate(cols)
        A = coo_matrix((np.ones(len(r)), (r, c)), shape=(n, n))
        _, lab = connected_components(A, directed=False)
    else:
        lab = np.arange(n)
    cache[key] = (st, lab)
    return cache[key]


def comp_id(model, s):
    st, lab = comps(model, len(s), s.count('1'))
    return lab[np.searchsorted(st, toint(s))]


def protected(model, s, content):
    st, lab = comps(model, len(s), s.count('1'))
    i = lab[np.searchsorted(st, toint(s))]
    L = len(s)
    for x in st[lab == i]:
        p = parse_objs(format(int(x), f'0{L}b'))
        if len(p) >= 2 and p != content: return False
    return True


def analyse(model, E):
    z = '0' * (G + E)
    mob = [u for u in words if comp_id(model, z + u + z + '0') == comp_id(model, z + '0' + u + z)]
    good = {}
    for i, u in enumerate(mob):
        for v in mob[i:]:
            s = z + u + z + v + z; t = z + v + z + u + z
            ok = (comp_id(model, s) == comp_id(model, t)) and protected(model, s, tuple(sorted((u, v))))
            good[(u, v)] = good[(v, u)] = ok
    cand = [u for u in mob if good[(u, u)]]
    for r in range(len(cand), 0, -1):
        for W in itertools.combinations(cand, r):
            if all(good[(a, b)] for a, b in itertools.combinations(W, 2)): return len(mob), list(W)
    return len(mob), []


t0 = time.time()
out = {}
for E in EXTRAS:
    hist, ex = {}, {}
    for m in range(2 ** len(edges)):
        model = tuple(e for e in range(len(edges)) if m >> e & 1)
        cache.clear()
        nm, W = analyse(model, E)
        hist[len(W)] = hist.get(len(W), 0) + 1
        if len(W) >= 2:
            ex[str([(format(edges[e][0], '03b'), format(edges[e][1], '03b')) for e in model])] = W
    out[E] = dict(hist=hist, examples=ex)
    print(f'E={E} (gaps of {G + E} zeros), words<= {MAXLEN} ({len(words)}): hist max|W| {hist}; '
          f'{len(ex)} models with |W|>=2; t={time.time() - t0:.0f}s', flush=True)
    for k, v in list(ex.items())[:8]:
        print('   ', k, '->', v)
json.dump(out, open(f'scan_pad_len{MAXLEN}.json', 'w'), indent=1)
