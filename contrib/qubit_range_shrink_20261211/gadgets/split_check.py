"""Finite conditions of the SPLIT compiler (see README.md, Theorem S).

Code W (d words of length l), data gate Gamma = [window [s, e) is a legal factor at the phase of word 0], data
term Gamma h'(words 0, 1) Gamma (range r_d = e - s), penalty Pi_j = [window [j, j + r_p) is NOT a legal factor].

Conditions checked (all exhaustive):
  ALIGN  : no legal factor of length r_d at the gate phase also has another phase.
  LIFT   : every string all of whose r_p-windows are legal factors admits one consistent phase (subset automaton
           on the de Bruijn graph never reaches the empty phase set); together with r_p >= l this says that the
           zero-penalty configurations are exactly the legal ones (Lemma S1).
  CONS_P : for every configuration with Gamma_0 = 1 and every overlapping penalty window j, Pi_j does not depend
           on the contents (a, b) in W^2 of words 0 and 1.
usage: python3 split_check.py d lmin lmax rmax   (searches codes; prints minimal max(r_d, r_p))
"""
import itertools, sys, time, json
import numpy as np
from align_search import factor_sets


def legal_tables(W, l, n):
    """boolean arrays (per phase) of length-n legal factors"""
    F = factor_sets(W, l, n)
    T = np.zeros((l, 2 ** n), bool)
    for p in range(l):
        T[p, list(F[p])] = True
    return T


def align_ok(W, l, s, rd):
    T = legal_tables(W, l, rd); phi = s % l
    return not (T[phi] & T[np.arange(l) != phi].any(0)).any()


def lift_ok(W, l, rp):
    """subset automaton on (rp-1)-blocks; phases sets of rp-blocks; check nonempty for all finite paths."""
    T = legal_tables(W, l, rp)                  # T[p, x]: rp-block x legal at phase p
    anyT = T.any(0)
    mask = (1 << (rp - 1)) - 1
    # start states: each legal rp-block with its phase set
    start = {}
    for x in np.nonzero(anyT)[0]:
        ps = frozenset(np.nonzero(T[:, x])[0].tolist())
        start.setdefault(int(x), ps)
    seen = set(); stack = []
    for x, ps in start.items():
        stack.append((x, ps))
    while stack:
        x, ps = stack.pop()
        if (x, ps) in seen:
            continue
        seen.add((x, ps))
        for b in (0, 1):
            y = ((x & mask) << 1) | b
            if not anyT[y]:
                continue
            nps = frozenset(((p + 1) % l) for p in ps if T[(p + 1) % l, y])
            if not nps:
                return False
            stack.append((y, nps))
    return True


def cons_ok(W, l, s, e, rp, Tany=None):
    if Tany is None:
        Tany = legal_tables(W, l, rp).any(0)
    W = list(W); d = len(W)
    kmin, kmax = s // l, (e - 1) // l
    ctxk = [k for k in range(kmin, kmax + 1) if k not in (0, 1)]
    Warr = np.array(W, dtype=np.int64)
    for j in range(s - rp + 1, e):
        lo, hi = min(s, j), max(e, j + rp)
        free = [p for p in range(lo, hi) if not (s <= p < e)]
        nc = d ** len(ctxk); nf = 2 ** len(free)
        # index grid: (ctx, free, a, b)
        ci = np.arange(nc)[:, None, None, None]; fi = np.arange(nf)[None, :, None, None]
        ai = np.arange(d)[None, None, :, None]; bi = np.arange(d)[None, None, None, :]
        val = np.zeros((nc, nf, d, d), dtype=np.int64)
        for p in range(j, j + rp):
            if s <= p < e:
                k, q = p // l, p % l
                if k == 0: wv = Warr[ai]
                elif k == 1: wv = Warr[bi]
                else:
                    t = ctxk.index(k); wv = Warr[(ci // d ** t) % d]
                bit = (wv >> (l - 1 - q)) & 1
            else:
                bit = (fi >> free.index(p)) & 1
            val = (val << 1) | bit
        g = Tany[val].reshape(nc * nf, d * d)
        if not (g.all(1) | (~g).all(1)).all():
            return False, j
    return True, None


def varying(W, l):
    return [q for q in range(l) if len(set((w >> (l - 1 - q)) & 1 for w in W)) > 1]


def all_align_codes(d, l, s, e, limit=200000):
    V = [q for q in range(l) if q >= s and q + l < e]
    if 2 ** len(V) < d:
        return
    fixedpos = [q for q in range(l) if q not in V]
    rd = e - s
    for fb in itertools.product((0, 1), repeat=len(fixedpos)):
        base = 0
        for q, b in zip(fixedpos, fb): base |= b << (l - 1 - q)
        cand = []
        for v in itertools.product((0, 1), repeat=len(V)):
            w = base
            for q, b in zip(V, v): w |= b << (l - 1 - q)
            cand.append(w)
        out = []

        def bt(i, code):
            if len(out) >= limit: return
            if len(code) == d:
                out.append(list(code)); return
            for jj in range(i, len(cand)):
                if len(cand) - jj < d - len(code): return
                code.append(cand[jj])
                if align_ok(code, l, s, rd): bt(jj + 1, code)
                code.pop()
        bt(0, [])
        yield from out


if __name__ == '__main__':
    d, lmin, lmax, rmax = map(int, sys.argv[1:5])
    t0 = time.time(); results = []
    for target in range(2, rmax + 1):          # overall range = max(r_d, r_p)
        hits = []
        for l in range(lmin, lmax + 1):
            for s in range(-(l - 1), l):
                for rd in range(2, target + 1):
                    e = s + rd
                    for W in all_align_codes(d, l, s, e):
                        if not lift_ok(W, l, target): continue
                        ok, _ = cons_ok(W, l, s, e, target)
                        if ok:
                            hits.append(dict(range=target, l=l, s=s, rd=rd, rp=target,
                                             W=[format(w, '0%db' % l) for w in W]))
                            break
        print(json.dumps(dict(d=d, target=target, n=len(hits), hits=hits[:3], t=round(time.time() - t0, 1))), flush=True)
        if hits: break


# ---------------------------------------------------------------------------------------------------------
# Variant with the LARGEST conserved penalty: F = union of components (under field rewrites of active gates)
# of r_p-blocks that contain no legal factor.
def rewrite_components(W, l, s, e, rp):
    import scipy.sparse as sps
    from scipy.sparse.csgraph import connected_components
    W = list(W); d = len(W); Warr = np.array(W, dtype=np.int64)
    kmin, kmax = s // l, (e - 1) // l
    ctxk = [k for k in range(kmin, kmax + 1) if k not in (0, 1)]
    src, dst = [], []
    for j in range(s - rp + 1, e):
        lo, hi = min(s, j), max(e, j + rp)
        free = [p for p in range(lo, hi) if not (s <= p < e)]
        nc = d ** len(ctxk); nf = 2 ** len(free)
        ci = np.arange(nc)[:, None, None, None]; fi = np.arange(nf)[None, :, None, None]
        ai = np.arange(d)[None, None, :, None]; bi = np.arange(d)[None, None, None, :]
        val = np.zeros((nc, nf, d, d), dtype=np.int64)
        for p in range(j, j + rp):
            if s <= p < e:
                k, q = p // l, p % l
                if k == 0: wv = Warr[ai]
                elif k == 1: wv = Warr[bi]
                else:
                    t = ctxk.index(k); wv = Warr[(ci // d ** t) % d]
                bit = (wv >> (l - 1 - q)) & 1
            else:
                bit = (fi >> free.index(p)) & 1
            val = (val << 1) | bit
        v = val.reshape(nc * nf, d * d)
        src.append(np.repeat(v[:, :1], d * d, 1).ravel()); dst.append(v.ravel())
    src = np.concatenate(src); dst = np.concatenate(dst)
    n = 2 ** rp
    G = sps.coo_matrix((np.ones(len(src)), (src, dst)), shape=(n, n))
    return connected_components(G, directed=False)[1]


def essential_edges(allowed, rp):
    """edges = rp-blocks; keep those lying on bi-infinite paths of the de Bruijn graph."""
    alive = allowed.copy(); n = 2 ** rp; mask = n - 1
    x = np.arange(n)
    while True:
        # an edge x has a successor if some (x<<1|b)&mask alive, predecessor if some (b<<(rp-1))|(x>>1) alive
        succ = alive[((x << 1) & mask)] | alive[((x << 1) & mask) | 1]
        pred = alive[x >> 1] | alive[(x >> 1) | (1 << (rp - 1))]
        new = alive & succ & pred
        if (new == alive).all(): return alive
        alive = new


def lift_ok_edges(W, l, rp, alive):
    T = legal_tables(W, l, rp)
    if (alive & ~T.any(0)).any(): return False
    mask = (1 << (rp - 1)) - 1
    seen = set(); stack = [(int(x), frozenset(np.nonzero(T[:, x])[0].tolist())) for x in np.nonzero(alive)[0]]
    while stack:
        x, ps = stack.pop()
        if (x, ps) in seen: continue
        seen.add((x, ps))
        for b in (0, 1):
            y = ((x & mask) << 1) | b
            if not alive[y]: continue
            nps = frozenset(((p + 1) % l) for p in ps if T[(p + 1) % l, y])
            if not nps: return False
            stack.append((y, nps))
    return True


def maxpen_ok(W, l, s, e, rp):
    comp = rewrite_components(W, l, s, e, rp)
    T = legal_tables(W, l, rp).any(0)
    good = np.zeros(comp.max() + 1, bool); good[comp[T]] = True
    allowed = good[comp]                      # blocks NOT penalised
    alive = essential_edges(allowed, rp)
    return lift_ok_edges(W, l, rp, alive), int((allowed & ~T).sum())


def transient_length(W, l, s, e, rp):
    """tau: longest finite future or past (in r_p-blocks) of an allowed block that is not essential.
    In an allowed string, every block with more than tau blocks on both sides is essential."""
    comp = rewrite_components(W, l, s, e, rp)
    T = legal_tables(W, l, rp).any(0)
    good = np.zeros(comp.max() + 1, bool); good[comp[T]] = True
    allowed = good[comp]; n = 2 ** rp; mask = n - 1
    # longest future: fut[x] = 0 if no allowed successor, else 1 + max fut[succ]; infinite if reaches a cycle
    import functools, sys
    sys.setrecursionlimit(100000)
    INF = 10 ** 9

    def longest(nbrs):
        state = {}; val = {}
        def go(x):
            if x in val: return val[x]
            if state.get(x) == 1: return INF      # cycle
            state[x] = 1; best = 0
            for y in nbrs(x):
                if allowed[y]: best = max(best, min(INF, 1 + go(y)))
            state[x] = 2; val[x] = best; return best
        return {int(x): go(int(x)) for x in np.nonzero(allowed)[0]}
    fut = longest(lambda x: (((x << 1) & mask), ((x << 1) & mask) | 1))
    past = longest(lambda x: (x >> 1, (x >> 1) | (1 << (rp - 1))))
    fin = [v for v in list(fut.values()) + list(past.values()) if v < INF]
    return max(fin) if fin else 0
