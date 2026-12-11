"""Frames and minimal gates for codeword compilers (family F, see README.md).

A frame is (l, D, c, s, e):
  * words of length l; positions D (sorted, 0 in D) may vary between words, the other positions carry the fixed
    bits c (tuple, in order of the non-D positions);
  * an alphabet A of d patterns on D (ints, bit for D[j] is (a >> (m-1-j)) & 1) gives the code
    W = {word with D-content a and constants c : a in A};
  * the gate window is [s, e) relative to the start of word 0 (s <= 0, e >= l + max(D) + 1), r = e - s;
  * fields are D (word 0) and D + l (word 1);
  * the gate is the MINIMAL gate T(A): window content is the restriction to [s, e) of some concatenation of codewords
    aligned with word 0 at position 0.  Any gate that is on for every legal aligned window contains T(A).
Window contents are ints, bit (r-1-k) = bit at position s+k.
"""
import numpy as np, itertools


class Frame:
    def __init__(self, l, D, c, s, e, shifted=False, share=None):
        self.l, self.D, self.c, self.s, self.e = l, tuple(D), tuple(c), s, e
        self.r = r = e - s; self.m = m = len(D)
        assert 0 in D
        if not shifted: assert s <= 0 and e >= l + max(D) + 1
        nonD = [q for q in range(l) if q not in D]; assert len(nonD) == len(c)
        self.const = dict(zip(nonD, c))
        # slots
        self.slots = {}                      # k -> list of (window offset, q)
        for k in range(r):
            p = s + k; self.slots.setdefault(p // l, []).append((k, p % l))
        self.slot_ids = sorted(self.slots)
        self.fields = [[k for k in range(r) if (s + k) // l == f and (s + k) % l in D] for f in (0, 1)]
        self.fmask = sum(1 << (r - 1 - k) for f in self.fields for k in f)
        # literal table: (slot kind = tuple of covered D indices, partial value) -> id
        self.lit_index = {} if share is None else share.lit_index
        self.lit_info = [] if share is None else share.lit_info   # (covered D index tuple, value)
        self.Dwin = [(k, q) for k in range(r) for q in [(s + k) % l] if q in D]
        self.cmask = 0; self.cval = 0
        for k in range(r):
            q = (s + k) % l
            if q not in D:
                self.cmask |= 1 << (r - 1 - k); self.cval |= self.const[q] << (r - 1 - k)

    def lit(self, cov, val):
        key = (cov, val)
        if key not in self.lit_index:
            self.lit_index[key] = len(self.lit_info); self.lit_info.append(key)
        return self.lit_index[key]

    def matches(self, lid):
        """patterns a in {0,1}^m whose restriction equals the literal's partial value."""
        cov, val = self.lit_info[lid]; m = self.m
        out = []
        for a in range(2 ** m):
            v = 0
            for j in cov: v = 2 * v + ((a >> (m - 1 - j)) & 1)
            if v == val: out.append(a)
        return out

    def lits_of(self, w):
        """literals of a window content (None if a constant bit is wrong)."""
        r = self.r
        if (w & self.cmask) != self.cval: return None
        out = []
        for sk in self.slot_ids:
            cov = []; val = 0
            for k, q in self.slots[sk]:
                if q in self.D:
                    j = self.D.index(q); cov.append(j); val = 2 * val + ((w >> (r - 1 - k)) & 1)
            if cov:
                # order covered indices by j (positions within slot are increasing in q, so in j)
                out.append(self.lit(tuple(cov), val))
        return tuple(out)

    def T_full(self):
        """all contents with correct constants, with their literal tuples."""
        r = self.r; ks = [k for k, q in self.Dwin]; n = len(ks)
        idx = np.arange(2 ** n, dtype=np.int64); w = np.full(2 ** n, self.cval, dtype=np.int64)
        for t, k in enumerate(ks): w |= ((idx >> (n - 1 - t)) & 1) << (r - 1 - k)
        lits = [self.lits_of(int(x)) for x in w]
        return w, lits

    def T(self, A):
        """bool array over 2^r: the minimal gate for alphabet A."""
        A = set(A); w, lits = self.T_full(); ok = {}
        good = np.zeros(2 ** self.r, bool)
        for x, ls in zip(w, lits):
            if all(ok.setdefault(lid, any(a in A for a in self.matches(lid))) for lid in ls): good[x] = True
        return good

    def words(self, A):
        out = []
        for a in A:
            wd = []
            for q in range(self.l):
                wd.append(str((a >> (self.m - 1 - self.D.index(q))) & 1) if q in self.D else str(self.const[q]))
            out.append(''.join(wd))
        return out

    def field_bad(self, delta):
        """FIELD: some field of window 0 and some field of window delta intersect without being equal."""
        F0 = [set(f) for f in self.fields]; Fd = [set(k + delta for k in f) for f in self.fields]
        return any(a & b and a != b for a in F0 for b in Fd)


def check(fr, A, spacing=True, nwit=1):
    """independent-style full check of CONS, EXCL, FIELD, SPACING on the minimal gate (numpy, all extensions).
    Returns dict with flags and first witness per failed condition."""
    r, l = fr.r, fr.l; T = fr.T(A); act = np.nonzero(T)[0].astype(np.int64)
    res = dict(CONS=True, EXCL=True, FIELD=True, SPACING=True, wit={})
    key = act & ~fr.fmask
    for delta in sorted([x for x in range(-(r - 1), r) if x], key=abs):
        nf = abs(delta); o = np.arange(2 ** nf, dtype=np.int64)
        if delta > 0: win = ((act[:, None] << nf) & ((1 << r) - 1)) | o[None, :]
        else: win = (act[:, None] >> nf) | (o[None, :] << (r - nf))
        g = T[win]
        order = np.argsort(key, kind='stable'); ks = key[order]; gs = g[order]
        starts = np.r_[0, np.nonzero(np.diff(ks))[0] + 1]
        mn = np.minimum.reduceat(gs.astype(np.int8), starts, 0); mx = np.maximum.reduceat(gs.astype(np.int8), starts, 0)
        bad = np.argwhere(mn != mx)
        if len(bad):
            res['CONS'] = False
            lst = res['wit'].setdefault('CONSall', [])
            for gi, oi in bad[:max(0, nwit - len(lst))]:
                st = starts[gi]; en = starts[gi + 1] if gi + 1 < len(starts) else len(ks)
                rows = order[st:en]; col = g[rows, oi]
                t_on = int(act[rows[np.argmax(col)]]); t_off = int(act[rows[np.argmin(col)]])
                lst.append((delta, t_on, t_off, int(oi)))
            res['wit'].setdefault('CONS', lst[0])
        if delta > 0 and g.any():
            allw = np.argwhere(g); i, oi = allw[0]; w = (delta, int(act[i]), int(oi))
            if delta < l or fr.field_bad(delta) or (spacing and l < delta < 2 * l):
                lst = res['wit'].setdefault('PAIRall', [])
                step = max(1, len(allw) // max(1, nwit))
                for i2, o2 in allw[::step][:max(0, nwit - len(lst))]: lst.append((delta, int(act[i2]), int(o2)))
            if delta < l: res['EXCL'] = False; res['wit'].setdefault('EXCL', w)
            if fr.field_bad(delta): res['FIELD'] = False; res['wit'].setdefault('FIELD', w)
            if l < delta < 2 * l: res['SPACING'] = False; res['wit'].setdefault('SPACING', w)
    if 2 * l > r: res['SPACING'] = False         # windows at distance >= r never exclude each other
    res['ok'] = res['CONS'] and res['EXCL'] and res['FIELD'] and (res['SPACING'] or not spacing)
    return res


def window_delta(fr, t, delta, o):
    """content of window delta given window-0 content t and extension bits o (as in check)."""
    r = fr.r; nf = abs(delta)
    if delta > 0: return ((t << nf) & ((1 << r) - 1)) | o
    return (t >> nf) | (o << (r - nf))
