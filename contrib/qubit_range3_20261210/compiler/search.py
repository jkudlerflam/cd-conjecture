"""Exhaustive search of word_gate designs: word = x(m) u(s), window a bits left .. b bits right, alphabet A.
For each d, the smallest range r for which some design passes CONS, EXCL, FIELD."""
import itertools, json, sys, time
from gated import Gate, word_gate

def fast_ok(g):
    # early-exit version of Gate.check, small |delta| first
    r, l = g.r, g.l
    import numpy as np
    order = sorted([dl for dl in range(-(r-1), r) if dl != 0], key=abs)
    fields0 = [set(f) for f in g.fpos]
    for delta in order:
        bits, iab, io, nab, no = g.configs(delta)
        gg = g.gamma(bits, delta).reshape(nab, no)
        if not (gg.all(0) | (~gg).all(0)).all(): return False
        if delta > 0 and gg.any():
            if delta < l: return False
            fd = [set(x+delta for x in f) for f in g.fpos]
            for F in fields0:
                for Fd in fd:
                    if F & Fd and F != Fd: return False
    return True

def search(m, Alist, rmax, smax=6):
    found = []
    for r in range(2*m+1, rmax+1):
        for s in range(1, smax+1):
            l = m+s
            for ab in range(0, r-(l+m)+1):
                for a in range(0, ab+1):
                    b = ab-a
                    if a > s or b > s or l+m+a+b != r: continue
                    for u in itertools.product((0, 1), repeat=s):
                        for A in Alist:
                            g = word_gate(u, m, a, b, A)
                            if fast_ok(g):
                                found.append(dict(r=r, m=m, l=l, u=''.join(map(str, u)), a=a, b=b, A=[format(x, '0%db' % m) for x in A]))
        if found: return found
    return found

if __name__ == '__main__':
    m = int(sys.argv[1]); size = int(sys.argv[2]); rmax = int(sys.argv[3])
    Alist = [A for A in itertools.combinations(range(2**m), size)]
    t = time.time(); f = search(m, Alist, rmax)
    print(m, size, 'min r =', f[0]['r'] if f else None, 'count', len(f), round(time.time()-t, 1), 's')
    for x in f[:6]: print(x)
