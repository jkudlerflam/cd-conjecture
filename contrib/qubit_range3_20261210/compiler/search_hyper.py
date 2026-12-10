"""Faster search for restricted alphabets A (size d) in {0,1}^m: EXCL/FIELD violations give forbidden
sub-alphabets (witness sets of <=4 field values); enumerate all d-subsets avoiding them, then run the full
check (CONS included) on the survivors."""
import itertools, sys, time, json
import numpy as np
from gated import Gate, word_gate
from search import fast_ok

def witnesses(g):
    m, l, r = g.m, g.l, g.r
    full = Gate(g.p, m, l, list(range(2**m)))
    W = set()
    fields0 = [set(f) for f in g.fpos]
    for delta in range(1, r):
        fd = [set(x+delta for x in f) for f in g.fpos]
        badfield = any(F & Fd and F != Fd for F in fields0 for Fd in fd)
        if not (delta < l or badfield): continue
        bits, iab, io, nab, no = full.configs(delta)
        ok = None
        for k, v in full.ctx:
            c = bits[delta+k] == v; ok = c if ok is None else ok & c
        vals = []
        for f in range(2):
            val = 0
            for t in range(m): val = val*2 + bits[delta+full.fpos[f][t]]
            vals.append(val)
        AB = np.array([(a, b) for a in range(2**m) for b in range(2**m)])
        a = AB[iab, 0]; b = AB[iab, 1]
        for x in np.unique(np.stack([a, b, vals[0], vals[1]], 1)[ok], axis=0):
            W.add(sum(1 << int(y) for y in set(x)))
    # minimal witnesses only
    W = sorted(W, key=lambda x: bin(x).count('1'))
    mins = []
    for w in W:
        if not any((v & w) == v for v in mins): mins.append(w)
    return mins

def search(m, d, rmax, smax=6, maxreport=4):
    subsets = np.array([sum(1 << i for i in c) for c in itertools.combinations(range(2**m), d)], dtype=np.int64)
    for r in range(2*m+1, rmax+1):
        found = []
        for s in range(1, smax+1):
            l = m+s
            for a in range(0, s+1):
                b = r-(l+m)-a
                if b < 0 or b > s: continue
                for u in itertools.product((0, 1), repeat=s):
                    g0 = word_gate(u, m, a, b, [0])
                    W = witnesses(g0)
                    alive = np.ones(len(subsets), bool)
                    for w in W: alive &= (subsets & w) != w
                    for S in subsets[alive]:
                        A = [i for i in range(2**m) if S >> i & 1]
                        g = word_gate(u, m, a, b, A)
                        if fast_ok(g):
                            found.append(dict(r=r, m=m, l=l, u=''.join(map(str, u)), a=a, b=b,
                                              A=[format(x, '0%db' % m) for x in A]))
        print('r', r, 'designs found', len(found), flush=True)
        if found: return found
    return []

if __name__ == '__main__':
    m, d, rmax = map(int, sys.argv[1:4]); t = time.time()
    f = search(m, d, rmax)
    print('m', m, 'd', d, 'min r', f[0]['r'] if f else None, round(time.time()-t, 1), 's')
    for x in f[:6]: print(json.dumps(x))
