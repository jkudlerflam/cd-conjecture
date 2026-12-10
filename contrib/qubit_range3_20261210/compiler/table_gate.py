"""Generic 'factor gate' checker.  A legal string is a concatenation of words of a code W (length l).
Gate window = [-k1, 2l+k2) around two abutting words: Gamma = [the k1 bits before are a suffix of a codeword]
[two codewords][the k2 bits after are a prefix of a codeword].  The data term rewrites the two full words.
Checks CONS, EXCL, FIELD exactly as gated.py but with set-valued constraints."""
import numpy as np, itertools, json, sys, time

class TableGate:
    def __init__(self, W, l, k1, k2):
        self.W = sorted(W); self.l = l; self.k1 = k1; self.k2 = k2; self.r = r = k1 + 2*l + k2
        Wset = set(W)
        suf = set(w & ((1 << k1) - 1) for w in W) if k1 else {0}
        pre = set(w >> (l-k2) for w in W) if k2 else {0}
        # table over window contents (bit r-1-p is position p)
        c = np.arange(2**r, dtype=np.int64)
        part = lambda lo, n: (c >> (r-lo-n)) & ((1 << n) - 1)
        isW = np.zeros(2**l, bool); isW[list(W)] = True
        sm = np.zeros(2**k1, bool); sm[list(suf)] = True
        pm = np.zeros(2**k2, bool); pm[list(pre)] = True
        self.T = sm[part(0, k1)] & isW[part(k1, l)] & isW[part(k1+l, l)] & pm[part(k1+2*l, k2)]
        self.fields = [list(range(k1, k1+l)), list(range(k1+l, k1+2*l))]

    def check(self, early=False):
        r, l = self.r, self.l; T = self.T
        act = np.nonzero(T)[0]                       # active window contents
        fmask = sum(1 << (r-1-p) for f in self.fields for p in f)
        key = act & ~fmask                           # contents with fields erased -> CONS classes
        res = dict(CONS=True, EXCL=True, FIELD=True, G=None, bad=[])
        F0 = [set(f) for f in self.fields]
        for delta in sorted([x for x in range(-(r-1), r) if x], key=abs):
            nf = abs(delta); o = np.arange(2**nf, dtype=np.int64)
            # window delta content: if delta>0: bits of act shifted left by delta, plus o in the low bits
            if delta > 0: win = ((act[:, None] << nf) & ((1 << r) - 1)) | o[None, :]
            else: win = (act[:, None] >> nf) | (o[None, :] << (r-nf))
            g = T[win]                               # shape (n_act, 2^nf)
            # CONS: within each key class, g identical for every o
            order = np.argsort(key, kind='stable'); ks = key[order]; gs = g[order]
            starts = np.r_[0, np.nonzero(np.diff(ks))[0]+1]
            mn = np.minimum.reduceat(gs.astype(np.int8), starts, 0); mx = np.maximum.reduceat(gs.astype(np.int8), starts, 0)
            if (mn != mx).any():
                res['CONS'] = False; res['bad'].append(('CONS', delta))
                if early: return res
            if delta > 0 and g.any():
                if delta < l:
                    res['EXCL'] = False; res['bad'].append(('EXCL', delta))
                    if early: return res
                Fd = [set(p+delta for p in f) for f in self.fields]
                if any(a & b and a != b for a in F0 for b in Fd):
                    res['FIELD'] = False; res['bad'].append(('FIELD', delta))
                    if early: return res
                if delta > l and (res['G'] is None or delta < res['G']): res['G'] = delta
        res['ok'] = res['CONS'] and res['EXCL'] and res['FIELD']
        if res['G'] is None: res['G'] = r
        return res

def comma_free_codes(l, d, limit=None):
    """backtracking enumeration of comma-free codes of size d (one word per necklace class)."""
    words = []; seen = set()
    for w in range(2**l):
        rots = [((w << k) | (w >> (l-k))) & ((1 << l)-1) for k in range(l)]
        if len(set(rots)) < l: continue           # periodic
        rep = min(rots)
        if rep in seen: continue
        seen.add(rep); words.append(rots)
    def ok(code):
        S = set(code)
        for a in code:
            for b in code:
                ab = (a << l) | b
                for k in range(1, l):
                    if ((ab >> (l-k)) & ((1 << l)-1)) in S: return False
        return True
    out = []
    def bt(i, code):
        if limit and len(out) >= limit: return
        if len(code) == d: out.append(list(code)); return
        if len(words) - i < d - len(code): return
        for w in words[i]:
            code.append(w)
            if ok(code): bt(i+1, code)
            code.pop()
        bt(i+1, code)
    bt(0, [])
    return out

if __name__ == '__main__':
    l, d = int(sys.argv[1]), int(sys.argv[2]); kmax = int(sys.argv[3])
    t = time.time(); codes = comma_free_codes(l, d)
    print('l', l, 'd', d, 'comma-free codes', len(codes), round(time.time()-t, 1), 's', flush=True)
    best = None
    for ktot in range(0, kmax+1):
        hits = []
        for k1 in range(0, ktot+1):
            k2 = ktot - k1
            for W in codes:
                g = TableGate(W, l, k1, k2)
                if g.check(early=True).get('ok', False): hits.append((k1, k2, [format(w, '0%db' % l) for w in W]))
        print('r', 2*l+ktot, 'hits', len(hits), hits[:3], flush=True)
        if hits: break
