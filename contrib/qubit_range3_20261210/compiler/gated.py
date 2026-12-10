"""Finite checks for the 'gated field' qubit compiler (see README.md / PROOF.md in this folder).

A gate is a window of r qubits.  Each window position is either a fixed context bit (0/1) or bit t of
data field f (f=0,1); field f occupies the contiguous positions start[f]..start[f]+m-1, start[1]=start[0]+l.
Gamma_i = [context of window i matches] * [both fields of window i spell words of A].
Checks (all offsets delta between two windows that overlap):
  CONS : if Gamma_0=1, changing the two fields of gate 0 inside A never changes Gamma_delta.
  EXCL : Gamma_0 = Gamma_delta = 1 is impossible for 0<delta<l.
  FIELD: if Gamma_0 = Gamma_delta = 1 then any field of 0 and any field of delta are equal or disjoint.
Also reports G = smallest delta>l with Gamma_0=Gamma_delta=1 possible (G>=2l means no extra penalty needed).
"""
import numpy as np, itertools, json, sys

class Gate:
    def __init__(self, pattern, m, l, A):
        # pattern: list of 0, 1, or (f, t)
        self.p = pattern; self.r = len(pattern); self.m = m; self.l = l
        self.A = sorted(set(A))
        self.ctx = [(k, v) for k, v in enumerate(pattern) if v in (0, 1)]   # None = wildcard (unchecked)
        self.fpos = [[None]*m for _ in range(2)]
        for k, v in enumerate(pattern):
            if isinstance(v, tuple): self.fpos[v[0]][v[1]] = k
        assert all(x is not None for f in self.fpos for x in f)
        self.Amask = np.zeros(2**m, bool); self.Amask[self.A] = True

    def gamma(self, bits, off):
        """bits: dict pos -> np array of 0/1 (all same length); window starts at off."""
        ok = None
        for k, v in self.ctx:
            c = bits[off+k] == v
            ok = c if ok is None else ok & c
        for f in range(2):
            val = 0
            for t in range(self.m): val = val*2 + bits[off+self.fpos[f][t]]
            c = self.Amask[val]
            ok = c if ok is None else ok & c
        return ok

    def configs(self, delta):
        """all configs with gate 0 active, fields (a,b) in A^2, free bits of window delta outside window 0.
        returns bits dict, index arrays (ab index, o index)."""
        r = self.r; lo = min(0, delta); hi = max(r, delta+r)
        free = [p for p in range(lo, hi) if (not (0 <= p < r) or self.p[p] is None) and (delta <= p < delta+r)]
        nab = len(self.A)**2; no = 2**len(free)
        AB = np.array([(a, b) for a in self.A for b in self.A])
        iab = np.repeat(np.arange(nab), no); io = np.tile(np.arange(no), nab)
        bits = {}
        for k, v in enumerate(self.p):
            if isinstance(v, tuple):
                f, t = v; bits[k] = (AB[iab, f] >> (self.m-1-t)) & 1
            elif v is not None: bits[k] = np.full(nab*no, v)
        for j, p in enumerate(free): bits[p] = (io >> j) & 1
        return bits, iab, io, nab, no

    def check(self):
        r, l, m = self.r, self.l, self.m; res = dict(CONS=True, EXCL=True, FIELD=True, G=None, bad=[])
        fields0 = [set(f) for f in self.fpos]
        for delta in range(-(r-1), r):
            if delta == 0: continue
            bits, iab, io, nab, no = self.configs(delta)
            g = self.gamma(bits, delta).reshape(nab, no)
            # CONS: for each o, g constant over ab
            if not (g.all(0) | (~g).all(0)).all():
                res['CONS'] = False; res['bad'].append(('CONS', delta))
            both = g.any()
            if delta > 0 and both:
                if delta < l: res['EXCL'] = False; res['bad'].append(('EXCL', delta))
                fd = [set(x+delta for x in f) for f in self.fpos]
                for F in fields0:
                    for Fd in fd:
                        if F & Fd and F != Fd: res['FIELD'] = False; res['bad'].append(('FIELD', delta))
                if delta > l and res['G'] is None: res['G'] = delta
        res['ok'] = res['CONS'] and res['EXCL'] and res['FIELD']
        if res['G'] is None: res['G'] = r  # windows disjoint beyond r: any delta>=r possible
        return res

def word_gate(u, m, a, b, A):
    """word = x(m) u ; window = a bits before field 0 through b bits after field 1."""
    s = len(u); l = m+s; pat = []
    for p in range(-a, l+m+b):
        q = p % l; f = p // l
        if q < m:
            assert f in (0, 1); pat.append((f, q))
        else: pat.append(u[q-m])
    return Gate(pat, m, l, A)

def nofactor(m, bad):
    return [x for x in range(2**m) if bad not in format(x, '0%db' % m)]

if __name__ == '__main__':
    pass

def general_gate(l, D, u, start, end, A, wild_other_fields=True):
    """word of length l, data positions D (sorted list, |D|=m), fixed bits u on the other positions (in order).
    Window = word positions [start, end) relative to word 0 (start may be negative).  Positions of fields of
    words other than 0 and 1 are wildcards."""
    m = len(D); fixed = [q for q in range(l) if q not in D]; pat = []
    for p in range(start, end):
        q = p % l; f = p // l
        if q in D:
            pat.append((f, D.index(q)) if f in (0, 1) else None)
        else: pat.append(u[fixed.index(q)])
    return Gate(pat, m, l, A)
