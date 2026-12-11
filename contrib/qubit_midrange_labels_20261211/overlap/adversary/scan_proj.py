"""[scan_proj variant] Strong-coupling (first-order projected) version: diagonal energies U*[pattern in F] with
U -> infinity select the manifold of configurations avoiding the forbidden 3-patterns F (000 always allowed); the
first-order dynamics is the literal move graph restricted to that manifold (P h P), an effective range-5 constrained
move graph not among the 64 literal ones.  Loops over all 128 F (000 allowed) x 64 move graphs.
Usage: python3 scan_proj.py MAXLEN E
---- original docstring:
Adversary re-scan of NOGO §4 row 1 (R = 3, all 64 number-conserving move graphs), own code, with a free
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
MAXLEN = int(sys.argv[1]); EXTRAS = [int(sys.argv[2])]
FORB = ()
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
    okm = np.ones(len(st), bool)
    for pos in range(L - R + 1):
        w = (st >> (L - R - pos)) & 7
        for f in FORB: okm &= (w != f)
    st = st[okm]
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
                    j = np.minimum(np.searchsorted(st, new), len(st) - 1)
                    keep = st[j] == new
                    rows.append(sel[keep]); cols.append(j[keep])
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
    j = np.searchsorted(st, toint(s))
    if j >= len(st) or st[j] != toint(s): return -1 - hash(s) % 10**9  # not in manifold: unique id
    return lab[j]


def protected(model, s, content):
    st, lab = comps(model, len(s), s.count('1'))
    j = np.searchsorted(st, toint(s))
    if j >= len(st) or st[j] != toint(s): return False
    i = lab[j]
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
E = EXTRAS[0]
hist, ex = {}, {}
for fm in range(256):
    if fm & 1: continue  # 000 must stay allowed
    FORB = tuple(f for f in range(8) if fm >> f & 1)
    for m in range(2 ** len(edges)):
        model = tuple(e for e in range(len(edges)) if m >> e & 1)
        cache.clear()
        nm, W = analyse(model, E)
        hist[len(W)] = hist.get(len(W), 0) + 1
        if len(W) >= 2 and len(ex) < 50:
            ex[str(([format(f, '03b') for f in FORB], [(format(edges[e][0], '03b'), format(edges[e][1], '03b')) for e in model]))] = W
    if fm % 32 == 0: print(f'  F-mask {fm}: hist so far {hist}; t={time.time()-t0:.0f}s', flush=True)
print(f'projected scan, words<={MAXLEN}, gaps {G+E}: hist max|W| {hist}; {len(ex)} examples with |W|>=2; t={time.time()-t0:.0f}s')
for k, v in list(ex.items())[:12]: print('   ', k, '->', v)
json.dump(dict(hist=hist, examples=ex), open(f'scan_proj_len{MAXLEN}_E{E}.json', 'w'), indent=1)
